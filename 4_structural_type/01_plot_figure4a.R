# Figure 4a — Kinase and TF gene partner frequency by cancer rarity tier
#
# Input:
#   ../data/fusion_reference_detail.csv   — pre-computed; derived from Mitelman DB
#                                           + FHCC + St. Jude fusion data
#
# Outputs (../figures/):
#   figure4a_gene_role_bars.{svg,png}

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
})

if (requireNamespace("systemfonts", quietly = TRUE)) {
  lib_path <- "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf"
  if (file.exists(lib_path)) {
    systemfonts::register_font(
      "Arial",
      plain      = lib_path,
      bold       = sub("Regular", "Bold",       lib_path),
      italic     = sub("Regular", "Italic",     lib_path),
      bolditalic = sub("Regular", "BoldItalic", lib_path))
  }
}

here    <- tryCatch(dirname(sys.frame(1)$ofile), error = function(e) getwd())
out_dir <- file.path(here, "..", "figures")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Arial"

save_fig <- function(p, stem, w, h) {
  ggsave(file.path(out_dir, paste0(stem, ".svg")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved", stem, "\n")
}

# ── Load data ──────────────────────────────────────────────────────────────────
df <- read.csv(file.path(here, "..", "data", "fusion_reference_detail.csv"),
               stringsAsFactors = FALSE)

rarity_levels <- c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)")
df$Rarity <- factor(df$Rarity, levels = rarity_levels)

# A::B vs B::A: keep the row with higher Count within same (Category, gene pair key)
df <- df %>%
  mutate(
    .is2 = !grepl(".*::.*::.*", Fusion_Gene),
    .key  = ifelse(.is2,
                   paste0(pmin(sub("::.*", "", Fusion_Gene), sub(".*::", "", Fusion_Gene)),
                          "::",
                          pmax(sub("::.*", "", Fusion_Gene), sub(".*::", "", Fusion_Gene))),
                   Fusion_Gene)
  ) %>%
  group_by(Category, .key) %>%
  slice_max(Count, n = 1, with_ties = FALSE) %>%
  ungroup() %>%
  select(-.is2, -.key)

# ── Figure 4a — Gene partner role × Rarity (TF and Kinase only) ───────────────
# Count fusions per tier with ≥1 Kinase gene OR ≥1 TF gene (5' and 3' combined)
# Denominator = total fusions in tier (from full df, not just annotated)
total_by_tier <- df %>%
  group_by(Rarity) %>%
  summarise(tier_total = sum(Count), .groups = "drop")

kinase_dat <- df %>%
  filter(!is.na(Gene1_Role) & Gene1_Role == "Kinase" |
         !is.na(Gene2_Role) & Gene2_Role == "Kinase") %>%
  group_by(Rarity) %>%
  summarise(n = sum(Count), .groups = "drop") %>%
  mutate(Role = "Kinase")

tf_dat <- df %>%
  filter(!is.na(Gene1_Role) & Gene1_Role == "Transcription Factor" |
         !is.na(Gene2_Role) & Gene2_Role == "Transcription Factor") %>%
  group_by(Rarity) %>%
  summarise(n = sum(Count), .groups = "drop") %>%
  mutate(Role = "TF")

role_tbl <- bind_rows(kinase_dat, tf_dat) %>%
  complete(Role, Rarity = rarity_levels, fill = list(n = 0)) %>%
  left_join(total_by_tier, by = "Rarity") %>%
  mutate(pct = n / tier_total * 100,
         Rarity = factor(Rarity, levels = rarity_levels),
         Role   = factor(Role, levels = c("Kinase", "TF")))

# Chi-square on 2×3 matrix (Kinase vs TF × rarity tier)
role_colors2 <- c("Kinase" = "#084594", "TF" = "#99000d")

p_role <- ggplot(role_tbl, aes(x = Rarity, y = pct, fill = Role)) +
  geom_col(position = "dodge", width = 0.6, color = "black", linewidth = 0.3) +
  geom_text(aes(label = sprintf("%.0f%%", pct)),
            position = position_dodge(width = 0.6), vjust = -0.4,
            color = "black", fontface = "bold", size = 3.2, family = FONT) +
  scale_fill_manual(values = role_colors2, name = "Gene role") +
  scale_x_discrete(labels = c("Common\n(≥6/100k)", "Rare\n(1–6/100k)", "Ultra Rare\n(<1/100k)")) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.08))) +
  labs(title = "Kinase and TF gene partner frequency by rarity tier",
       x = NULL, y = "% of all fusions") +
  theme_classic(base_family = FONT, base_size = 13) +
  theme(plot.title     = element_text(face = "bold", size = 12),
        axis.text.x    = element_text(size = 12, color = "black"),
        axis.text.y    = element_text(size = 11, color = "black"),
        axis.title.y   = element_text(size = 12, face = "bold"),
        legend.position = "right",
        legend.text    = element_text(size = 11))
save_fig(p_role, "figure4a_gene_role_bars", 9.5, 6)

cat("\nFigure 4a outputs saved to", out_dir, "\n")
