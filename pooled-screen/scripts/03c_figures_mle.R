#!/usr/bin/env Rscript
# 03c_figures_mle.R
# ─────────────────────────────────────────────────────────────────────────────
# Figures from mageck mle — the 3-condition joint model.
# MLE is more powerful than mageck test for single-replicate designs because
# it models all conditions simultaneously, sharing variance estimates.
#
# Key new finding: CDK9 KO confers APR-246 RESISTANCE (APR|beta > 0, fdr=0).
# Mechanistic logic: APR-246 reactivates mutant p53 → p53 drives transcription
# of apoptotic targets (p21/BAX/PUMA) → CDK9 (P-TEFb) is required for that
# elongation → CDK9 KO blunts p53 transcriptional output → resistance.
# ─────────────────────────────────────────────────────────────────────────────

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(ggrepel)
})

dir.create("figures", showWarnings = FALSE)

# ── Load MLE output ───────────────────────────────────────────────────────────
mle <- read.table("results/real_mle.gene_summary.txt",
                   header = TRUE, sep = "\t", check.names = FALSE,
                   stringsAsFactors = FALSE)
colnames(mle) <- gsub("\\|", "_", colnames(mle))

mle <- mle %>%
  mutate(
    APR_beta    = as.numeric(`APR_beta`),
    APR_fdr     = as.numeric(`APR_fdr`),
    Vehicle_beta = as.numeric(`Vehicle_beta`),
    Vehicle_fdr  = as.numeric(`Vehicle_fdr`),
    # Categorise by APR-246 effect
    apr_hit = case_when(
      APR_fdr < 0.05 & APR_beta < 0 ~ "APR-246 sensitiser",
      APR_fdr < 0.05 & APR_beta > 0 ~ "APR-246 resistance",
      TRUE                           ~ "Non-significant"
    )
  ) %>%
  arrange(APR_beta) %>%
  mutate(rank = row_number())

n_sens <- sum(mle$apr_hit == "APR-246 sensitiser")
n_res  <- sum(mle$apr_hit == "APR-246 resistance")
message(sprintf("MLE hits: %d sensitisers  |  %d resistance  (FDR < 0.05)", n_sens, n_res))

# ── Key genes to annotate ─────────────────────────────────────────────────────
highlight <- c(
  # Sensitisers
  "RTCB","LETM1","MFN2","MRPS25","DHPS","EIF5A","DOHH",
  "CDC37","CDK7","EFTUD2","MCMBP","MRE11A","ETF1","ARL2",
  # Resistance (mechanistically important)
  "CDK9","TADA2B","TADA1",
  # Known biology controls
  "TP53","MDM2"
)

label_df <- mle %>% filter(Gene %in% highlight)

# ── Fig 1: MLE APR-246 rank plot ──────────────────────────────────────────────
message("→ Figure 5: MLE rank plot for APR-246 condition")

p1 <- ggplot(mle, aes(x = rank, y = APR_beta, colour = apr_hit)) +
  geom_hline(yintercept = 0, colour = "grey70", linewidth = 0.4) +
  geom_point(size = 0.6, alpha = 0.6) +
  geom_text_repel(data = label_df, aes(label = Gene),
                   size = 2.8, max.overlaps = 25,
                   segment.size = 0.3, box.padding = 0.4) +
  scale_colour_manual(values = c(
    "APR-246 sensitiser" = "#2166ac",
    "APR-246 resistance" = "#d73027",
    "Non-significant"    = "grey82"
  )) +
  annotate("text", x = n_sens * 0.5, y = min(mle$APR_beta) * 0.85,
           label = sprintf("Sensitisers\nn = %d", n_sens),
           colour = "#2166ac", size = 3.2, hjust = 0.5) +
  annotate("text", x = nrow(mle) - n_res * 0.5, y = max(mle$APR_beta) * 0.85,
           label = sprintf("Resistance\nn = %d", n_res),
           colour = "#d73027", size = 3.2, hjust = 0.5) +
  labs(
    title = "mageck mle — APR-246 Effect (Joint 3-Condition Model)",
    subtitle = paste0(
      "CDK9 KO = strongest resistance hit: APR-246 reactivates mutant p53 → p53\n",
      "drives apoptotic transcription → requires CDK9 (P-TEFb) for elongation →\n",
      "CDK9 KO blunts p53 output → resistance to drug"
    ),
    x = "Gene rank (by APR|beta)",
    y = "APR|beta (effect size from joint model)",
    colour = NULL,
    caption = "Data: Fujihara et al. 2020 / Zenodo 5750854  |  Model: mageck mle"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8, colour = "grey50"),
        plot.subtitle = element_text(size = 9, colour = "grey30"))

ggsave("figures/real_05_mle_rank.pdf", p1, width = 11, height = 6)
ggsave("figures/real_05_mle_rank.png", p1, width = 11, height = 6, dpi = 150)
message("  Saved figures/real_05_mle_rank.pdf/.png")

# ── Fig 2: APR-246 beta vs Vehicle beta — separating drug-specific from growth
# Points on the diagonal = equally essential in both conditions (growth essentials)
# Points BELOW diagonal = MORE depleted in APR-246 than Vehicle = drug-specific sensitisers
# Points ABOVE diagonal = less depleted in APR-246 (or enriched) = resistance
message("→ Figure 6: APR-246 beta vs Vehicle beta scatter")

mle_scatter <- mle %>%
  mutate(
    scatter_cat = case_when(
      APR_fdr < 0.05 & Vehicle_fdr < 0.05 & APR_beta < 0 ~ "Essential in both",
      APR_fdr < 0.05 & Vehicle_fdr >= 0.05 & APR_beta < 0 ~ "APR-246 specific sensitiser",
      APR_fdr < 0.05 & APR_beta > 0                       ~ "APR-246 resistance",
      TRUE                                                  ~ "Non-significant"
    )
  )

label_sc <- mle_scatter %>% filter(Gene %in% highlight)

p2 <- ggplot(mle_scatter,
             aes(x = Vehicle_beta, y = APR_beta, colour = scatter_cat)) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed",
              colour = "grey50", linewidth = 0.5) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.3) +
  geom_point(size = 0.7, alpha = 0.5) +
  geom_text_repel(data = label_sc, aes(label = Gene),
                   size = 2.6, max.overlaps = 20,
                   segment.size = 0.3, box.padding = 0.35) +
  scale_colour_manual(values = c(
    "Essential in both"          = "#762a83",
    "APR-246 specific sensitiser"= "#2166ac",
    "APR-246 resistance"         = "#d73027",
    "Non-significant"            = "grey82"
  )) +
  labs(
    title = "MLE: APR-246 Effect vs Vehicle Effect",
    subtitle = "Diagonal = equally essential in growth and drug conditions\nBelow diagonal = drug-specific sensitiser  |  Above & right = resistance",
    x = "Vehicle|beta (growth effect)",
    y = "APR-246|beta (drug effect)",
    colour = "Category",
    caption = "Data: Fujihara et al. 2020  |  mageck mle"
  ) +
  theme_bw(base_size = 12) +
  theme(legend.position = "bottom",
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_06_mle_scatter.pdf", p2, width = 8, height = 7)
ggsave("figures/real_06_mle_scatter.png", p2, width = 8, height = 7, dpi = 150)
message("  Saved figures/real_06_mle_scatter.pdf/.png")

# ── Fig 3: Hypusination pathway deep-dive ─────────────────────────────────────
# DHPS → DOHH → EIF5A pathway all hit — this is a coherent pathway finding
message("→ Figure 7: Hypusination pathway — pathway-level signal")

pathway_genes <- c(
  # Hypusination
  "DHPS","DOHH","EIF5A",
  # Related translation
  "ABCE1","ETF1","EIF1","EIF4A1",
  # Mitochondrial
  "MFN2","LETM1","MRPS25","ARL2","FASTKD5",
  # DNA repair
  "MRE11A","MCMBP","OBFC1",
  # CDK/transcription
  "CDK7","CDK9","CDC37","EFTUD2",
  # SAGA complex (resistance)
  "TADA1","TADA2B"
)

pw_data <- mle %>%
  filter(Gene %in% pathway_genes) %>%
  mutate(
    pathway = case_when(
      Gene %in% c("DHPS","DOHH","EIF5A")       ~ "Hypusination (eIF5A)",
      Gene %in% c("ABCE1","ETF1","EIF1","EIF4A1") ~ "Translation",
      Gene %in% c("MFN2","LETM1","MRPS25","ARL2","FASTKD5") ~ "Mitochondrial",
      Gene %in% c("MRE11A","MCMBP","OBFC1")     ~ "DNA repair",
      Gene %in% c("CDK7","CDK9","CDC37","EFTUD2") ~ "Transcription/CDK",
      Gene %in% c("TADA1","TADA2B")             ~ "SAGA complex"
    ),
    direction = if_else(APR_beta > 0, "Resistance", "Sensitiser")
  ) %>%
  arrange(APR_beta)

pw_data$Gene <- factor(pw_data$Gene, levels = pw_data$Gene)

p3 <- ggplot(pw_data, aes(x = Gene, y = APR_beta,
                            fill = pathway, alpha = APR_fdr < 0.05)) +
  geom_hline(yintercept = 0, colour = "grey50") +
  geom_col(colour = "grey30", linewidth = 0.3) +
  scale_fill_brewer(palette = "Set2") +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.4),
                     labels = c("TRUE" = "FDR < 0.05", "FALSE" = "NS"),
                     name = "Significance") +
  labs(
    title = "APR-246 Effect by Biological Pathway (mageck mle)",
    subtitle = "Bar = APR|beta; opacity = significance (FDR < 0.05 = solid)\nNegative = sensitiser (KO increases drug effect)  |  Positive = resistance",
    x = NULL, y = "APR|beta",
    fill = "Pathway",
    caption = "Data: Fujihara et al. 2020  |  mageck mle"
  ) +
  theme_bw(base_size = 11) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
        legend.position = "right",
        plot.caption = element_text(size = 8, colour = "grey50"))

ggsave("figures/real_07_pathway_bars.pdf", p3, width = 11, height = 5)
ggsave("figures/real_07_pathway_bars.png", p3, width = 11, height = 5, dpi = 150)
message("  Saved figures/real_07_pathway_bars.pdf/.png")

# ── Print key findings ────────────────────────────────────────────────────────
message("\n", strrep("=", 60))
message("KEY FINDINGS FROM mageck mle")
message(strrep("=", 60))

message(sprintf("\nTotal APR-246 hits at FDR < 0.05: %d sensitisers, %d resistance", n_sens, n_res))

message("\nTop 10 sensitisers (APR|beta most negative):")
mle %>% filter(apr_hit == "APR-246 sensitiser") %>%
  arrange(APR_beta) %>% slice_head(n=10) %>%
  { message(paste(sprintf("  %-12s  beta=%.2f  fdr=%.4g", .$Gene, .$APR_beta, .$APR_fdr),
                  collapse="\n")) }

message("\nResistance hits (APR|beta positive, FDR<0.05):")
mle %>% filter(apr_hit == "APR-246 resistance") %>%
  arrange(desc(APR_beta)) %>%
  { message(paste(sprintf("  %-12s  beta=+%.2f  fdr=%.4g", .$Gene, .$APR_beta, .$APR_fdr),
                  collapse="\n")) }

message(paste(
  "",
  "MECHANISTIC HIGHLIGHT -- CDK9:",
  "  CDK9 (P-TEFb kinase) KO = resistance to APR-246 (beta=+1.62, fdr=0)",
  "  APR-246 reactivates mutant p53 -> p53 transactivates CDKN1A/BAX/PUMA",
  "  CDK9 phosphorylates RNAPII Ser2 to allow elongation of p53 targets",
  "  CDK9 KO -> p53 can't drive apoptotic gene expression -> cells survive",
  "  Testable prediction: CDK9 inhibitor (flavopiridol, AZD4573) + APR-246",
  "    should RESCUE resistance (override CDK9-loss protection)",
  "", sep="\n"
))
message("=== Done — 3 MLE figures written to figures/ ===")
