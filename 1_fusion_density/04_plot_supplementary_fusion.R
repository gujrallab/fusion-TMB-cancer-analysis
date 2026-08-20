# Supplementary Figures — Fusion Density
#
# Generates supplementary fusion-density figures:
#   S1      : Raw scatter by rarity tier with per-tier regression lines (Supp Fig S1)
#   S2      : Unadjusted scatter, pediatric cancers excluded (S2_scatter)
#   S3      : Age-adjusted scatter with per-rarity tier regression lines (S3_scatter)
#
# Data source: analysis/merged_analysis_table.csv (canonical)
#              analysis/age_by_category.csv
#
# Outputs: code/figures/suppfig_fusion_S1.{svg,png}
#                        suppfig_fusion_S2_scatter.{svg,png}
#                        suppfig_fusion_S3_scatter.{svg,png}

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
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

ANALYSIS_DIR <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/analysis"
out_dir      <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/code/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

FONT <- "Arial"

save_fig <- function(p, stem, w, h) {
  ggsave(file.path(out_dir, paste0(stem, ".svg")), p, width = w, height = h)
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 300)
  cat("Saved", stem, "\n")
}

rarity_colors <- c("Common (>=6/100k)"    = "#1f77b4",
                   "Rare (1-6/100k)"      = "#ff7f0e",
                   "Ultra Rare (<1/100k)" = "#d62728")
rarity_levels <- c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)")
source_shapes <- c("Mitelman DB"     = 16,
                   "FHCC cohort"     = 17,
                   "St. Jude cohort" = 15)

base_theme <- theme_bw(base_family = FONT, base_size = 12) +
  theme(plot.title        = element_text(face = "bold"),
        legend.background = element_rect(fill = scales::alpha("white", 0.6), color = NA),
        legend.position   = c(0.02, 0.02),
        legend.justification = c(0, 0))

# ── Load data ─────────────────────────────────────────────────────────────────
fus_raw <- read.csv(file.path(ANALYSIS_DIR, "merged_analysis_table.csv"), stringsAsFactors = FALSE)
age     <- read.csv(file.path(ANALYSIS_DIR, "age_by_category.csv"),
                    stringsAsFactors = FALSE)[, c("Category", "Median_Age")]

fus <- merge(fus_raw, age, by = "Category")

df <- fus[fus$Fusion_per_1000_cases > 0 & fus$Incidence_Rate_per_100k > 0, ]
df$Rarity      <- factor(df$Rarity, levels = rarity_levels)
df$Data_Source <- factor(df$Data_Source, levels = c("Mitelman DB", "FHCC cohort", "St. Jude cohort"))

# ── Supp Fig S1 — Raw scatter by rarity with per-tier regression lines ─────────
li <- log10(df$Incidence_Rate_per_100k)
lf <- log10(df$Fusion_per_1000_cases)
ct_all <- cor.test(li, lf, method = "pearson")

stats <- lapply(rarity_levels, function(g) {
  sub <- df[df$Rarity == g, ]
  ct  <- cor.test(log10(sub$Incidence_Rate_per_100k),
                  log10(sub$Fusion_per_1000_cases), method = "pearson")
  data.frame(g = g, r = ct$estimate, p = ct$p.value,
             lo = ct$conf.int[1], hi = ct$conf.int[2])
})
stats <- do.call(rbind, stats)

make_lbl <- function(g)
  sprintf("%s: r=%.2f [%.2f,%.2f], p=%.3g",
          sub(" \\(.*","",g),
          stats$r[stats$g==g], stats$lo[stats$g==g],
          stats$hi[stats$g==g], stats$p[stats$g==g])

title_s1 <- sprintf("Fusion density vs incidence by rarity tier (r=%.2f [%.2f,%.2f], p=%.3g)",
                     ct_all$estimate, ct_all$conf.int[1], ct_all$conf.int[2], ct_all$p.value)

p_s1 <- ggplot(df, aes(x = Incidence_Rate_per_100k, y = Fusion_per_1000_cases,
                        color = Rarity, shape = Data_Source)) +
  geom_point(alpha = 0.85, size = 2.4) +
  geom_smooth(aes(group = Rarity, color = Rarity), method = "lm",
              se = FALSE, linewidth = 1) +
  geom_text_repel(aes(label = Category), size = 2.3, family = FONT,
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                  box.padding = 0.25, min.segment.length = 0) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl("Common (>=6/100k)"),   hjust=1.05, vjust=1.5,
           color="#1f77b4", size=4.3, fontface="bold", family=FONT) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl("Rare (1-6/100k)"),     hjust=1.05, vjust=3.0,
           color="#ff7f0e", size=4.3, fontface="bold", family=FONT) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl("Ultra Rare (<1/100k)"),hjust=1.05, vjust=4.5,
           color="#d62728", size=4.3, fontface="bold", family=FONT) +
  scale_x_log10() + scale_y_log10() +
  scale_color_manual(values = rarity_colors) +
  scale_shape_manual(values = source_shapes) +
  labs(title = title_s1, x = "SEER incidence (per 100,000/yr)",
       y = "Fusion events per 1,000 cases", color = NULL, shape = NULL) + base_theme
save_fig(p_s1, "suppfig_fusion_S1", 9.5, 7.5)

# ── Supp Fig S2 — Unadjusted scatter, pediatric cancers excluded ──────────────
PAED <- c("Desmoplastic Small Round Cell Tumor (DSRCT)", "Rhabdomyosarcoma",
          "Ewing Sarcoma", "Hepatoblastoma", "Neuroblastoma", "Wilms Tumor")
df_nopaed <- df[!df$Category %in% PAED, ]

ct_s2 <- cor.test(log10(df_nopaed$Incidence_Rate_per_100k),
                  log10(df_nopaed$Fusion_per_1000_cases), method = "pearson")
cat(sprintf("[S2 scatter] r=%.3f, p=%.4g, n=%d (pediatric excluded)\n",
            ct_s2$estimate, ct_s2$p.value, nrow(df_nopaed)))

title_s2 <- sprintf("Fusion density vs incidence, pediatric excluded (r=%.2f [%.2f,%.2f], p=%.3g)",
                    ct_s2$estimate, ct_s2$conf.int[1], ct_s2$conf.int[2], ct_s2$p.value)

p_s2sc <- ggplot(df_nopaed, aes(x = Incidence_Rate_per_100k, y = Fusion_per_1000_cases,
                                  color = Rarity, shape = Data_Source)) +
  geom_smooth(data = df_nopaed, aes(x = Incidence_Rate_per_100k, y = Fusion_per_1000_cases),
              method = "lm", se = FALSE, colour = "black", linewidth = 1.2, inherit.aes = FALSE) +
  geom_point(alpha = 0.85, size = 2.4) +
  geom_text_repel(aes(label = Category), size = 2.3, family = FONT,
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                  box.padding = 0.25, min.segment.length = 0) +
  scale_x_log10() + scale_y_log10() +
  scale_color_manual(values = rarity_colors) +
  scale_shape_manual(values = source_shapes) +
  labs(title = title_s2,
       x = "SEER age-adjusted incidence rate (per 100,000/yr)",
       y = "Fusion events per 1,000 cases/samples",
       color = NULL, shape = NULL) + base_theme
save_fig(p_s2sc, "suppfig_fusion_S2_scatter", 9, 7)

# ── Supp Fig S3 — Age-adjusted scatter with per-rarity tier regression lines ───
lf_a <- log10(df$Fusion_per_1000_cases)
df$Resid_Fusion <- residuals(lm(lf_a ~ df$Median_Age))

li_a   <- log10(df$Incidence_Rate_per_100k)
ct_s3  <- cor.test(li_a, df$Resid_Fusion, method = "pearson")
cat(sprintf("[S3 scatter] r=%.3f, p=%.4g, n=%d\n", ct_s3$estimate, ct_s3$p.value, nrow(df)))

stats3 <- lapply(rarity_levels, function(g) {
  sub <- df[df$Rarity == g, ]
  ct  <- cor.test(log10(sub$Incidence_Rate_per_100k), sub$Resid_Fusion, method = "pearson")
  data.frame(g = g, r = ct$estimate, p = ct$p.value,
             lo = ct$conf.int[1], hi = ct$conf.int[2])
})
stats3 <- do.call(rbind, stats3)

make_lbl3 <- function(g)
  sprintf("%s: r=%.2f [%.2f,%.2f], p=%.3g",
          sub(" \\(.*","",g),
          stats3$r[stats3$g==g], stats3$lo[stats3$g==g],
          stats3$hi[stats3$g==g], stats3$p[stats3$g==g])

title_s3 <- sprintf("Fusion density (age-adjusted) vs incidence by rarity tier (r=%.2f [%.2f,%.2f], p=%.3g)",
                    ct_s3$estimate, ct_s3$conf.int[1], ct_s3$conf.int[2], ct_s3$p.value)

p_s3sc <- ggplot(df, aes(x = Incidence_Rate_per_100k, y = Resid_Fusion,
                          color = Rarity, shape = Data_Source)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_point(alpha = 0.85, size = 2.4) +
  geom_smooth(aes(group = Rarity, color = Rarity), method = "lm",
              se = FALSE, linewidth = 1) +
  geom_text_repel(aes(label = Category), size = 2.3, family = FONT,
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                  box.padding = 0.25, min.segment.length = 0) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl3("Common (>=6/100k)"),   hjust=1.05, vjust=1.5,
           color="#1f77b4", size=4.3, fontface="bold", family=FONT) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl3("Rare (1-6/100k)"),     hjust=1.05, vjust=3.0,
           color="#ff7f0e", size=4.3, fontface="bold", family=FONT) +
  annotate("text", x=Inf, y=Inf,
           label=make_lbl3("Ultra Rare (<1/100k)"),hjust=1.05, vjust=4.5,
           color="#d62728", size=4.3, fontface="bold", family=FONT) +
  scale_x_log10() +
  scale_color_manual(values = rarity_colors) +
  scale_shape_manual(values = source_shapes) +
  labs(title = title_s3,
       x = "SEER age-adjusted incidence rate (per 100,000/yr)",
       y = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
       color = NULL, shape = NULL) + base_theme
save_fig(p_s3sc, "suppfig_fusion_S3_scatter", 9.5, 7.5)

cat("\nSupplementary fusion figures saved to", out_dir, "\n")
