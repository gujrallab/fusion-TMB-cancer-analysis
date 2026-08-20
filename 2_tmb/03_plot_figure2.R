# Figure 2a     — TMB (WES/WGS only) vs cancer incidence (unadjusted)
# Figure 2a_adj — TMB (WES/WGS only, age-adjusted) vs cancer incidence
# Figure 2b     — Fusion density vs TMB (unadjusted)
# Figure 2b_adj — Fusion density vs TMB (age-adjusted, partial correlation)
#
# Fig 2a / 2a_adj: TMB/07 and TMB/08 production scripts
# Fig 2b / 2b_adj: fusion_tmb/04 and fusion_tmb/08 production scripts
# Data: TMB/tcga_tmb_by_seer_category_wesonly.csv
#       analysis/MASTER_AGE_REFERENCES.csv  (2a_adj age)
#       fusion_tmb/fusion_tmb_master.csv    (2b / 2b_adj)
#       analysis/age_by_category.csv        (2b_adj age)
# Output: code/figures/figure2a.{svg,png}, figure2a_ageadj.{svg,png}
#                       figure2b.{svg,png}, figure2b_ageadj.{svg,png}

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

prep_tmb <- function(df) {
  df$Rarity <- factor(sapply(df$Incidence_Rate_per_100k, classify_rarity),
                      levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))
  df$Data_Source <- ifelse(grepl("GDC", df$Data_Source), "GDC",
                           ifelse(grepl("PCAWG|cBioPortal", df$Data_Source), "PCAWG/cBioPortal", "Literature"))
  df$Data_Source <- factor(df$Data_Source, levels = c("GDC", "PCAWG/cBioPortal", "Literature"))
  df$Q25_TMB <- suppressWarnings(as.numeric(df$Q25_TMB))
  df$Q75_TMB <- suppressWarnings(as.numeric(df$Q75_TMB))
  df
}

color_vals <- c("Common (>=6/100k)" = "#1f77b4", "Rare (1-6/100k)" = "#ff7f0e", "Ultra Rare (<1/100k)" = "#d62728")
shape_vals <- c("GDC" = 16, "PCAWG/cBioPortal" = 17, "Literature" = 15)

base_theme <- theme_bw(base_family = "Arial", base_size = 12) +
  theme(plot.title        = element_text(face = "bold"),
        legend.background = element_rect(fill = alpha("white", 0.6), color = NA))

# ── Figure 2a — TMB vs incidence (unadjusted, WES/WGS only) ──────────────────
df <- prep_tmb(read.csv(file.path(TMB_DIR, "tcga_tmb_by_seer_category_wesonly.csv"), stringsAsFactors = FALSE))

ct    <- cor.test(log10(df$Incidence_Rate_per_100k), log10(df$Median_TMB), method = "pearson")
r     <- ct$estimate
pval  <- ct$p.value
ci_lo <- ct$conf.int[1]
ci_hi <- ct$conf.int[2]
cat(sprintf("Pearson r = %.3f [95%% CI %.3f, %.3f], p = %.4g, n = %d (WES/WGS only, no targeted panel data)\n", r, ci_lo, ci_hi, pval, nrow(df)))

title_str <- sprintf("TMB (WES/WGS only) vs cancer incidence (r = %.2f [%.2f, %.2f], p = %.3f)", r, ci_lo, ci_hi, pval)

p <- ggplot(df, aes(x = Incidence_Rate_per_100k, y = Median_TMB, color = Rarity, shape = Data_Source)) +
  geom_smooth(data = df, aes(x = Incidence_Rate_per_100k, y = Median_TMB),
              method = "lm", se = FALSE, colour = "black", linewidth = 1.2, inherit.aes = FALSE) +
  geom_errorbar(
    data = df[!is.na(df$Q25_TMB) & !is.na(df$Q75_TMB) & df$Q25_TMB != df$Q75_TMB, ],
    aes(ymin = Q25_TMB, ymax = Q75_TMB),
    width = 0, linewidth = 0.4, alpha = 0.5
  ) +
  geom_point(alpha = 0.8, size = 2.2) +
  geom_text_repel(
    aes(label = Category), size = 2.5, family = "Arial",
    max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
    box.padding = 0.25, min.segment.length = 0
  ) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = color_vals) +
  scale_shape_manual(values = shape_vals) +
  labs(
    title = title_str,
    x     = "SEER age-adjusted incidence rate (per 100,000/yr)",
    y     = "Median TMB (somatic mutations/Mb)",
    color = NULL,
    shape = NULL
  ) +
  base_theme +
  theme(legend.position = c(0.85, 0.88))

ggsave(file.path(out_dir, "figure2a.svg"), p, width = 9, height = 7)
ggsave(file.path(out_dir, "figure2a.png"), p, width = 9, height = 7, dpi = 150)
cat("Saved figure2a.svg and figure2a.png\n")

# ── Figure 2b — Fusion density vs TMB (unadjusted, by rarity) ────────────────
# Exact copy of fusion_tmb/04_plot_fusion_vs_tmb_by_rarity_overall.R
df2 <- read.csv(file.path(FUSION_TMB, "fusion_tmb_master.csv"), stringsAsFactors = FALSE)
df2 <- df2[!df2$Category %in% c("Pleomorphic Sarcoma", "Myeloproliferative Neoplasm (MPN)"), ]
df2$TMB_Q25 <- suppressWarnings(as.numeric(df2$TMB_Q25))
df2$TMB_Q75 <- suppressWarnings(as.numeric(df2$TMB_Q75))
df2$Rarity  <- factor(df2$Rarity, levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))
df2$TMB_Data_Source <- ifelse(grepl("GDC", df2$TMB_Data_Source), "GDC",
                               ifelse(grepl("PCAWG|cBioPortal", df2$TMB_Data_Source), "PCAWG/cBioPortal-derived",
                                      "Literature-reported"))
df2$TMB_Data_Source <- factor(df2$TMB_Data_Source,
                               levels = c("GDC", "PCAWG/cBioPortal-derived", "Literature-reported"))

ct2 <- cor.test(log10(df2$Fusion_per_1000_cases), log10(df2$TMB_Value), method = "pearson")
cat(sprintf("Pearson r (fusion vs TMB, log-log) = %.3f [95%% CI %.3f, %.3f], p = %.4g, n = %d\n",
            ct2$estimate, ct2$conf.int[1], ct2$conf.int[2], ct2$p.value, nrow(df2)))

title_str2 <- sprintf("Fusion events vs TMB, by rarity tier (r = %.2f [%.2f, %.2f], p = %.3g)",
                       ct2$estimate, ct2$conf.int[1], ct2$conf.int[2], ct2$p.value)

shape_vals2 <- c("GDC" = 16, "PCAWG/cBioPortal-derived" = 17, "Literature-reported" = 15)

p2 <- ggplot(df2, aes(x = Fusion_per_1000_cases, y = TMB_Value)) +
  geom_errorbar(
    data = df2[!is.na(df2$TMB_Q25) & df2$TMB_Q25 > 0, ],
    aes(ymin = TMB_Q25, ymax = TMB_Q75, color = Rarity),
    width = 0, linewidth = 0.4, alpha = 0.5
  ) +
  geom_point(aes(color = Rarity, shape = TMB_Data_Source), alpha = 0.85, size = 2.6) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 1.1, linetype = "solid") +
  geom_text_repel(aes(label = Category, color = Rarity), size = 2.3, family = "Arial",
                   max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                   box.padding = 0.25, min.segment.length = 0, show.legend = FALSE) +
  scale_x_log10() +
  scale_y_log10() +
  scale_color_manual(values = color_vals) +
  scale_shape_manual(values = shape_vals2) +
  labs(
    title = title_str2,
    x     = "Fusion events per 1,000 cases/samples",
    y     = "Median TMB (somatic mutations/Mb)",
    color = NULL,
    shape = NULL
  ) +
  base_theme +
  theme(legend.position   = c(0.02, 0.98),
        legend.justification = c(0, 1))

ggsave(file.path(out_dir, "figure2b.svg"), p2, width = 9.5, height = 7.5)
ggsave(file.path(out_dir, "figure2b.png"), p2, width = 9.5, height = 7.5, dpi = 150)
cat("Saved figure2b.svg and figure2b.png\n")

# ── Figure 2a_ageadj — TMB (age-adjusted) vs incidence ────────────────────────
# Exact copy of TMB/08_plot_tmb_wesonly_ageadj.R (single overall regression line)
tmb_adj <- prep_tmb(read.csv(file.path(TMB_DIR, "tcga_tmb_by_seer_category_wesonly.csv"), stringsAsFactors = FALSE))
age_ref  <- read.csv(file.path(ANALYSIS_DIR, "MASTER_AGE_REFERENCES.csv"), stringsAsFactors = FALSE)[, c("Category", "Median_Age")]

dfa <- merge(tmb_adj, age_ref, by = "Category")
dfa <- dfa[!is.na(dfa$Median_Age) & dfa$Median_TMB > 0 & dfa$Incidence_Rate_per_100k > 0, ]

lt_a  <- log10(dfa$Median_TMB)
fit_a <- lm(lt_a ~ dfa$Median_Age)
dfa$Resid_TMB <- residuals(fit_a)
dfa$Resid_Q25 <- log10(dfa$Q25_TMB) - (coef(fit_a)[2] * dfa$Median_Age + coef(fit_a)[1])
dfa$Resid_Q75 <- log10(dfa$Q75_TMB) - (coef(fit_a)[2] * dfa$Median_Age + coef(fit_a)[1])

cta <- cor.test(log10(dfa$Incidence_Rate_per_100k), dfa$Resid_TMB, method = "pearson")
cat(sprintf("Pearson r (age-adjusted TMB vs incidence) = %.3f [95%% CI %.3f, %.3f], p = %.4g, n = %d\n",
            cta$estimate, cta$conf.int[1], cta$conf.int[2], cta$p.value, nrow(dfa)))

pa <- ggplot(dfa, aes(x = Incidence_Rate_per_100k, y = Resid_TMB, color = Rarity, shape = Data_Source)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_errorbar(
    data = dfa[!is.na(dfa$Q25_TMB) & !is.na(dfa$Q75_TMB) & dfa$Q25_TMB != dfa$Q75_TMB, ],
    aes(ymin = Resid_Q25, ymax = Resid_Q75),
    width = 0, linewidth = 0.4, alpha = 0.5
  ) +
  geom_point(alpha = 0.8, size = 2.2) +
  geom_text_repel(aes(label = Category), size = 2.5, family = "Arial",
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                  box.padding = 0.25, min.segment.length = 0) +
  geom_smooth(aes(x = Incidence_Rate_per_100k, y = Resid_TMB), inherit.aes = FALSE,
              method = "lm", se = FALSE, colour = "black", linewidth = 1.2) +
  scale_x_log10() +
  scale_color_manual(values = color_vals) +
  scale_shape_manual(values = shape_vals) +
  labs(
    title = sprintf("TMB (WES/WGS only, age-adjusted) vs cancer incidence (r = %.2f [%.2f, %.2f], p = %.3f)",
                    cta$estimate, cta$conf.int[1], cta$conf.int[2], cta$p.value),
    x     = "SEER age-adjusted incidence rate (per 100,000/yr)",
    y     = "TMB residual (log10 mut/Mb, age-adjusted)",
    color = NULL, shape = NULL
  ) +
  base_theme + theme(legend.position = c(0.85, 0.12))

ggsave(file.path(out_dir, "figure2a_ageadj.svg"), pa, width = 9, height = 7)
ggsave(file.path(out_dir, "figure2a_ageadj.png"), pa, width = 9, height = 7, dpi = 150)
cat("Saved figure2a_ageadj.svg and figure2a_ageadj.png\n")

# ── Figure 2b_ageadj — Fusion density vs TMB (age-adjusted, partial corr) ──────
# Exact copy of fusion_tmb/08_plot_fusion_vs_tmb_ageadj_by_rarity_overall.R
fus_adj  <- read.csv(file.path(FUSION_TMB, "fusion_tmb_master.csv"), stringsAsFactors = FALSE)
age_fus2 <- read.csv(file.path(ANALYSIS_DIR, "age_by_category.csv"), stringsAsFactors = FALSE)[, c("Category", "Median_Age")]

dfb <- merge(fus_adj, age_fus2, by = "Category")
dfb <- dfb[!dfb$Category %in% c("Pleomorphic Sarcoma", "Myeloproliferative Neoplasm (MPN)"), ]
dfb$TMB_Q25 <- suppressWarnings(as.numeric(dfb$TMB_Q25))
dfb$TMB_Q75 <- suppressWarnings(as.numeric(dfb$TMB_Q75))
dfb$Rarity  <- factor(dfb$Rarity, levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))
dfb$TMB_Data_Source <- ifelse(grepl("GDC", dfb$TMB_Data_Source), "GDC",
                               ifelse(grepl("PCAWG|cBioPortal", dfb$TMB_Data_Source), "PCAWG/cBioPortal-derived",
                                      "Literature-reported"))
dfb$TMB_Data_Source <- factor(dfb$TMB_Data_Source,
                               levels = c("GDC", "PCAWG/cBioPortal-derived", "Literature-reported"))

lf_b <- log10(dfb$Fusion_per_1000_cases)
lt_b <- log10(dfb$TMB_Value)
fit_fb <- lm(lf_b ~ dfb$Median_Age); dfb$Resid_Fusion <- residuals(fit_fb)
fit_tb <- lm(lt_b ~ dfb$Median_Age); dfb$Resid_TMB    <- residuals(fit_tb)

has_iqr_b <- !is.na(dfb$TMB_Q25) & dfb$TMB_Q25 > 0
dfb$Resid_Q25 <- NA; dfb$Resid_Q75 <- NA
dfb$Resid_Q25[has_iqr_b] <- log10(dfb$TMB_Q25[has_iqr_b]) - (coef(fit_tb)[2] * dfb$Median_Age[has_iqr_b] + coef(fit_tb)[1])
dfb$Resid_Q75[has_iqr_b] <- log10(dfb$TMB_Q75[has_iqr_b]) - (coef(fit_tb)[2] * dfb$Median_Age[has_iqr_b] + coef(fit_tb)[1])

ctb <- cor.test(dfb$Resid_Fusion, dfb$Resid_TMB, method = "pearson")
cat(sprintf("Partial Pearson r (age-adj fusion vs TMB) = %.3f [95%% CI %.3f, %.3f], p = %.4g, n=%d\n",
            ctb$estimate, ctb$conf.int[1], ctb$conf.int[2], ctb$p.value, nrow(dfb)))

pb <- ggplot(dfb, aes(x = Resid_Fusion, y = Resid_TMB)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_vline(xintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_errorbar(data = dfb[has_iqr_b, ],
                aes(ymin = Resid_Q25, ymax = Resid_Q75, color = Rarity),
                width = 0, linewidth = 0.4, alpha = 0.5) +
  geom_point(aes(color = Rarity, shape = TMB_Data_Source), alpha = 0.85, size = 2.6) +
  geom_smooth(method = "lm", se = FALSE, color = "black", linewidth = 1.1) +
  geom_text_repel(aes(label = Category, color = Rarity), size = 2.3, family = "Arial",
                   max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                   box.padding = 0.25, min.segment.length = 0, show.legend = FALSE) +
  scale_color_manual(values = color_vals) +
  scale_shape_manual(values = shape_vals2) +
  labs(
    title = sprintf("Fusion vs TMB (age-adjusted), by rarity tier (r = %.2f [%.2f, %.2f], p = %.3g)",
                    ctb$estimate, ctb$conf.int[1], ctb$conf.int[2], ctb$p.value),
    x     = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
    y     = "TMB residual (log10 mut/Mb, age-adjusted)",
    color = NULL, shape = NULL
  ) +
  base_theme + theme(legend.position = c(0.02, 0.98), legend.justification = c(0, 1))

ggsave(file.path(out_dir, "figure2b_ageadj.svg"), pb, width = 9.5, height = 7.5)
ggsave(file.path(out_dir, "figure2b_ageadj.png"), pb, width = 9.5, height = 7.5, dpi = 150)
cat("Saved figure2b_ageadj.svg and figure2b_ageadj.png\n")
