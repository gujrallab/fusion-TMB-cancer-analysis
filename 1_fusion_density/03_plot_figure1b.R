# Figure 1b — Fusion events (age-adjusted) vs cancer incidence
#
# Exact copy of analysis/08_plot_pearson_log_ageadj.R
# Data source: analysis/merged_analysis_table.csv (canonical, 71 categories)
#              analysis/age_by_category.csv (canonical)
# Output: code/figures/figure1b.{svg,png}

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

ANALYSIS_DIR <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/analysis"
out_dir      <- "/fh/secure/research/gujral_t/GujralLabShared/Joel/Mitelman/code/figures"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

mit <- read.csv(file.path(ANALYSIS_DIR, "merged_analysis_table.csv"), stringsAsFactors = FALSE)
age <- read.csv(file.path(ANALYSIS_DIR, "age_by_category.csv"), stringsAsFactors = FALSE)[,
        c("Category", "Median_Age")]

df <- merge(mit, age, by = "Category")
df <- df[df$Fusion_per_1000_cases > 0 & df$Incidence_Rate_per_100k > 0, ]
df$Rarity      <- factor(df$Rarity,      levels = c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)"))
df$Data_Source <- factor(df$Data_Source, levels = c("Mitelman DB", "FHCC cohort", "St. Jude cohort"))

cat(sprintf("Categories after merge with age data: %d (of %d total Mitelman categories)\n",
            nrow(df), nrow(mit)))

li  <- log10(df$Incidence_Rate_per_100k)
lf  <- log10(df$Fusion_per_1000_cases)
age <- df$Median_Age

fit_f <- lm(lf ~ age)
df$Resid_Fusion <- residuals(fit_f)

ct    <- cor.test(li, df$Resid_Fusion, method = "pearson")
r     <- ct$estimate
pval  <- ct$p.value
ci_lo <- ct$conf.int[1]
ci_hi <- ct$conf.int[2]
cat(sprintf("Pearson r (raw incidence vs age-adjusted fusion residual) = %.3f [95%% CI %.3f, %.3f], p = %.4g\n", r, ci_lo, ci_hi, pval))

title_str <- sprintf("Fusion events (age-adjusted) vs cancer incidence (r = %.2f [%.2f, %.2f], p = %.3f)", r, ci_lo, ci_hi, pval)

p <- ggplot(df, aes(x = Incidence_Rate_per_100k, y = Resid_Fusion, color = Rarity, shape = Data_Source)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_point(alpha = 0.8, size = 2.2) +
  geom_text_repel(
    aes(label = Category), size = 2.5, family = "Arial",
    max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
    box.padding = 0.25, min.segment.length = 0
  ) +
  geom_smooth(
    aes(x = Incidence_Rate_per_100k, y = Resid_Fusion), inherit.aes = FALSE,
    method = "lm", se = FALSE, colour = "black", linewidth = 1.2
  ) +
  scale_x_log10() +
  scale_color_manual(values = c("Common (>=6/100k)" = "#1f77b4", "Rare (1-6/100k)" = "#ff7f0e", "Ultra Rare (<1/100k)" = "#d62728")) +
  scale_shape_manual(values = c("Mitelman DB" = 16, "FHCC cohort" = 17, "St. Jude cohort" = 15)) +
  labs(
    title = title_str,
    x     = "SEER age-adjusted incidence rate (per 100,000/yr)",
    y     = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
    color = NULL,
    shape = NULL
  ) +
  theme_bw(base_family = "Arial", base_size = 12) +
  theme(
    plot.title        = element_text(face = "bold"),
    legend.position   = c(0.02, 0.02),
    legend.justification = c(0, 0),
    legend.background = element_rect(fill = alpha("white", 0.6), color = NA)
  )

ggsave(file.path(out_dir, "figure1b.svg"), p, width = 9, height = 7)
ggsave(file.path(out_dir, "figure1b.png"), p, width = 9, height = 7, dpi = 150)
cat("Saved figure1b.svg and figure1b.png\n")
