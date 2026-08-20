# Supplementary TMB Figures
#
#   Supp Fig S4: TMB (age-adjusted) vs incidence by rarity tier
#   Supp Fig S5: Fusion density vs TMB (age-adjusted), TCGA fusions only
#
# S4: exact copy of TMB/10_plot_tmb_wesonly_ageadj_by_rarity.R
# S5: exact copy of fusion_tmb/18_plot_fusion_vs_tmb_tcga_only_ageadj.R
# Data source: TMB/tcga_tmb_by_seer_category_wesonly.csv
#              analysis/MASTER_AGE_REFERENCES.csv (S4 age)
#              fusion_tmb/fusion_tmb_tcga_only_master.csv
#              analysis/age_by_category.csv (S5 age)
# Output: code/figures/suppfig_S4.{svg,png}, suppfig_S5.{svg,png}

library(ggplot2)
library(ggrepel)
library(systemfonts)

register_font(
  "Arial",
  plain      = "/usr/share/fonts/truetype/liberation2/LiberationSans-Regular.ttf",
  bold       = "/usr/share/fonts/truetype/liberation2/LiberationSans-Bold.ttf",
  italic     = "/usr/share/fonts/truetype/liberation2/LiberationSans-Italic.ttf",
  bolditalic = "/usr/share/fonts/truetype/liberation2/LiberationSans-BoldItalic.ttf"
)

TMB_DIR      <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/TMB"
ANALYSIS_DIR <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/analysis"
FUSION_TMB   <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/fusion_tmb"
out_dir      <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/code/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

classify_rarity <- function(r) {
  if (r < 1) return("Ultra Rare (<1/100k)")
  if (r < 6) return("Rare (1-6/100k)")
  return("Common (>=6/100k)")
}

color_vals <- c("Common (>=6/100k)" = "#1f77b4", "Rare (1-6/100k)" = "#ff7f0e", "Ultra Rare (<1/100k)" = "#d62728")

# ── Supp Fig S4 — TMB (age-adjusted) vs incidence by rarity ──────────────────
tmb <- read.csv(file.path(TMB_DIR, "tcga_tmb_by_seer_category_wesonly.csv"), stringsAsFactors = FALSE)
age_tmb <- read.csv(file.path(ANALYSIS_DIR, "MASTER_AGE_REFERENCES.csv"), stringsAsFactors = FALSE)[, c("Category", "Median_Age")]

df <- merge(tmb, age_tmb, by = "Category")
df <- df[!is.na(df$Median_Age) & df$Median_TMB > 0 & df$Incidence_Rate_per_100k > 0, ]

df$Rarity <- factor(sapply(df$Incidence_Rate_per_100k, classify_rarity),
                    levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))
df$Data_Source <- ifelse(grepl("GDC", df$Data_Source), "GDC",
                         ifelse(grepl("PCAWG|cBioPortal", df$Data_Source), "PCAWG/cBioPortal", "Literature"))
df$Data_Source <- factor(df$Data_Source, levels = c("GDC", "PCAWG/cBioPortal", "Literature"))
df$Q25_TMB <- suppressWarnings(as.numeric(df$Q25_TMB))
df$Q75_TMB <- suppressWarnings(as.numeric(df$Q75_TMB))

cat(sprintf("Categories after merge with age data (WES/WGS only): %d\n", nrow(df)))

lt    <- log10(df$Median_TMB)
age_v <- df$Median_Age
fit_t <- lm(lt ~ age_v)
df$Resid_TMB <- residuals(fit_t)
df$Resid_Q25 <- log10(df$Q25_TMB) - (coef(fit_t)[2] * df$Median_Age + coef(fit_t)[1])
df$Resid_Q75 <- log10(df$Q75_TMB) - (coef(fit_t)[2] * df$Median_Age + coef(fit_t)[1])

ct_all <- cor.test(log10(df$Incidence_Rate_per_100k), df$Resid_TMB, method = "pearson")
cat(sprintf("Overall Pearson r (age-adjusted, WES/WGS only) = %.3f [95%% CI %.3f, %.3f], p = %.4g\n",
            ct_all$estimate, ct_all$conf.int[1], ct_all$conf.int[2], ct_all$p.value))

stats_by_group <- lapply(levels(df$Rarity), function(g) {
  sub <- df[df$Rarity == g, ]
  ct <- cor.test(log10(sub$Incidence_Rate_per_100k), sub$Resid_TMB, method = "pearson")
  cat(sprintf("%s: n=%d, r=%.3f [95%% CI %.3f, %.3f], p=%.4g\n", g, nrow(sub), ct$estimate, ct$conf.int[1], ct$conf.int[2], ct$p.value))
  data.frame(Rarity = g, n = nrow(sub), r = ct$estimate, p = ct$p.value, ci_lo = ct$conf.int[1], ci_hi = ct$conf.int[2])
})
stats_by_group <- do.call(rbind, stats_by_group)

label_common <- sprintf("Common: r=%.2f [%.2f,%.2f], p=%.3g",
                         stats_by_group$r[stats_by_group$Rarity=="Common (>=6/100k)"],
                         stats_by_group$ci_lo[stats_by_group$Rarity=="Common (>=6/100k)"],
                         stats_by_group$ci_hi[stats_by_group$Rarity=="Common (>=6/100k)"],
                         stats_by_group$p[stats_by_group$Rarity=="Common (>=6/100k)"])
label_rare <- sprintf("Rare: r=%.2f [%.2f,%.2f], p=%.3g",
                       stats_by_group$r[stats_by_group$Rarity=="Rare (1-6/100k)"],
                       stats_by_group$ci_lo[stats_by_group$Rarity=="Rare (1-6/100k)"],
                       stats_by_group$ci_hi[stats_by_group$Rarity=="Rare (1-6/100k)"],
                       stats_by_group$p[stats_by_group$Rarity=="Rare (1-6/100k)"])
label_ultra <- sprintf("Ultra Rare: r=%.2f [%.2f,%.2f], p=%.3g",
                        stats_by_group$r[stats_by_group$Rarity=="Ultra Rare (<1/100k)"],
                        stats_by_group$ci_lo[stats_by_group$Rarity=="Ultra Rare (<1/100k)"],
                        stats_by_group$ci_hi[stats_by_group$Rarity=="Ultra Rare (<1/100k)"],
                        stats_by_group$p[stats_by_group$Rarity=="Ultra Rare (<1/100k)"])

title_s4 <- sprintf("TMB (WES/WGS only, age-adjusted) vs cancer incidence (r = %.2f [%.2f, %.2f], p = %.3f)",
                     ct_all$estimate, ct_all$conf.int[1], ct_all$conf.int[2], ct_all$p.value)

p_s4 <- ggplot(df, aes(x = Incidence_Rate_per_100k, y = Resid_TMB, color = Rarity, shape = Data_Source)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_errorbar(data = df[!is.na(df$Q25_TMB) & !is.na(df$Q75_TMB) & df$Q25_TMB != df$Q75_TMB, ],
                aes(ymin = Resid_Q25, ymax = Resid_Q75), width = 0, linewidth = 0.4, alpha = 0.5) +
  geom_point(alpha = 0.8, size = 2.2) +
  geom_text_repel(
    aes(label = Category), size = 2.5, family = "Arial",
    max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
    box.padding = 0.25, min.segment.length = 0
  ) +
  geom_smooth(aes(x = Incidence_Rate_per_100k, y = Resid_TMB, group = Rarity, color = Rarity),
              method = "lm", se = FALSE, linewidth = 1, linetype = "solid") +
  scale_x_log10() +
  scale_color_manual(values = color_vals) +
  scale_shape_manual(values = c("GDC" = 16, "PCAWG/cBioPortal" = 17, "Literature" = 15)) +
  annotate("text", x = Inf, y = Inf, label = label_common, hjust = 1.05, vjust = 1.5,
           color = "#1f77b4", size = 4.3, fontface = "bold", family = "Arial") +
  annotate("text", x = Inf, y = Inf, label = label_rare, hjust = 1.05, vjust = 3.0,
           color = "#ff7f0e", size = 4.3, fontface = "bold", family = "Arial") +
  annotate("text", x = Inf, y = Inf, label = label_ultra, hjust = 1.05, vjust = 4.5,
           color = "#d62728", size = 4.3, fontface = "bold", family = "Arial") +
  labs(
    title = title_s4,
    x     = "SEER age-adjusted incidence rate (per 100,000/yr)",
    y     = "TMB residual (log10 mut/Mb, age-adjusted)",
    color = NULL,
    shape = NULL
  ) +
  theme_bw(base_family = "Arial", base_size = 12) +
  theme(
    plot.title        = element_text(face = "bold"),
    legend.position   = c(0.15, 0.12),
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )

ggsave(file.path(out_dir, "suppfig_S4.svg"), p_s4, width = 9.5, height = 7.5)
ggsave(file.path(out_dir, "suppfig_S4.png"), p_s4, width = 9.5, height = 7.5, dpi = 150)
cat("Saved suppfig_S4.svg and suppfig_S4.png\n")

# ── Supp Fig S5 — Fusion vs TMB (age-adjusted), TCGA fusions only ─────────────
# Exact copy of fusion_tmb/18_plot_fusion_vs_tmb_tcga_only_ageadj.R
fus_tcga <- read.csv(file.path(FUSION_TMB, "fusion_tmb_tcga_only_master.csv"), stringsAsFactors = FALSE)
age_fus  <- read.csv(file.path(ANALYSIS_DIR, "age_by_category.csv"), stringsAsFactors = FALSE)[, c("Category", "Median_Age")]

df5 <- merge(fus_tcga, age_fus, by = "Category")
df5$TMB_Q25 <- suppressWarnings(as.numeric(df5$TMB_Q25))
df5$TMB_Q75 <- suppressWarnings(as.numeric(df5$TMB_Q75))
df5$Rarity  <- factor(df5$Rarity, levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))

cat(sprintf("Categories after merge with age data (TCGA only): %d (of %d total)\n", nrow(df5), nrow(fus_tcga)))

lf5 <- log10(df5$Fusion_per_1000_cases)
lt5 <- log10(df5$Median_TMB)

fit_f5 <- lm(lf5 ~ df5$Median_Age)
df5$Resid_Fusion <- residuals(fit_f5)
fit_t5 <- lm(lt5 ~ df5$Median_Age)
df5$Resid_TMB <- residuals(fit_t5)

has_tmb_iqr5 <- !is.na(df5$TMB_Q25) & df5$TMB_Q25 > 0
df5$Resid_TMB_Q25 <- NA
df5$Resid_TMB_Q75 <- NA
df5$Resid_TMB_Q25[has_tmb_iqr5] <- log10(df5$TMB_Q25[has_tmb_iqr5]) - (coef(fit_t5)[2] * df5$Median_Age[has_tmb_iqr5] + coef(fit_t5)[1])
df5$Resid_TMB_Q75[has_tmb_iqr5] <- log10(df5$TMB_Q75[has_tmb_iqr5]) - (coef(fit_t5)[2] * df5$Median_Age[has_tmb_iqr5] + coef(fit_t5)[1])

ct5 <- cor.test(df5$Resid_Fusion, df5$Resid_TMB, method = "pearson")
cat(sprintf("TCGA-only partial Pearson r (age-adjusted) = %.3f [95%% CI %.3f, %.3f], p = %.4g, n=%d\n",
            ct5$estimate, ct5$conf.int[1], ct5$conf.int[2], ct5$p.value, nrow(df5)))

title_s5 <- sprintf("Fusion vs TMB (age-adjusted), TCGA fusions only (r = %.2f [%.2f, %.2f], p = %.3g)",
                     ct5$estimate, ct5$conf.int[1], ct5$conf.int[2], ct5$p.value)

p_s5 <- ggplot(df5, aes(x = Resid_Fusion, y = Resid_TMB)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_errorbar(
    data = df5[has_tmb_iqr5, ],
    aes(ymin = Resid_TMB_Q25, ymax = Resid_TMB_Q75, color = Rarity),
    width = 0, linewidth = 0.4, alpha = 0.5
  ) +
  geom_point(aes(color = Rarity), alpha = 0.85, size = 2.6) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 1.1, linetype = "solid") +
  geom_text_repel(aes(label = Category, color = Rarity), size = 2.3, family = "Arial",
                   max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                   box.padding = 0.25, min.segment.length = 0, show.legend = FALSE) +
  scale_color_manual(values = color_vals) +
  labs(
    title = title_s5,
    x     = "Fusion residual (log10 fusions/1,000 cases, age-adjusted)",
    y     = "TMB residual (log10 mut/Mb, age-adjusted)",
    color = NULL
  ) +
  theme_bw(base_family = "Arial", base_size = 12) +
  theme(
    plot.title        = element_text(face = "bold"),
    legend.position   = c(0.15, 0.84),
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )

ggsave(file.path(out_dir, "suppfig_S5.svg"), p_s5, width = 9.5, height = 7.5)
ggsave(file.path(out_dir, "suppfig_S5.png"), p_s5, width = 9.5, height = 7.5, dpi = 150)
cat("Saved suppfig_S5.svg and suppfig_S5.png\n")

cat("\nSupplementary TMB figures saved to", out_dir, "\n")
