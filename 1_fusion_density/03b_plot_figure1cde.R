# Figures 1c, 1d, 1e
#
#   Fig 1c — Fusion density (age-adjusted) by rarity tier (violin)
#   Fig 1d — Fusion density (age-adjusted) vs incidence by tumor type (scatter)
#   Fig 1e — Fusion density (raw) by tumor type (violin)
#
# Reads:   fusion_density_table.csv   (from 02_compute_fusion_density.py)
#          ../data/age_by_category.csv
#          ../data/tumor_type_by_category.csv
# Outputs: ../figures/figure1c.{svg,png}
#           ../figures/figure1d.{svg,png}
#           ../figures/figure1e.{svg,png}

suppressPackageStartupMessages({
  library(ggplot2)
  library(ggrepel)
  library(ggsignif)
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
  ggsave(file.path(out_dir, paste0(stem, ".png")), p, width = w, height = h, dpi = 150)
  cat("Saved", stem, "\n")
}

fmt_p <- function(p) {
  if (p < 0.001) return("p<0.001")
  sprintf("p=%.3g", p)
}

rarity_colors <- c("Common (>=6/100k)"   = "#1f77b4",
                   "Rare (1-6/100k)"     = "#ff7f0e",
                   "Ultra Rare (<1/100k)" = "#d62728")
rarity_levels <- c("Common (>=6/100k)", "Rare (1-6/100k)", "Ultra Rare (<1/100k)")
source_shapes <- c("Mitelman DB" = 16, "FHCC cohort" = 17, "St. Jude cohort" = 15)
source_levels <- c("Mitelman DB", "FHCC cohort", "St. Jude cohort")

# ── Load base data (canonical production files) ────────────────────────────────
mit <- read.csv(file.path(ANALYSIS_DIR, "merged_analysis_table.csv"), stringsAsFactors = FALSE)
age <- read.csv(file.path(ANALYSIS_DIR, "age_by_category.csv"),
                stringsAsFactors = FALSE)[, c("Category", "Median_Age")]
tt  <- read.csv(file.path(ANALYSIS_DIR, "tumor_type_by_category.csv"),
                stringsAsFactors = FALSE)

mit_m <- mit  # merged_analysis_table.csv has no pre-stored Median_Age column

# ── Figure 1c — Violin: age-adjusted fusion density by rarity tier ─────────────
df_c <- merge(mit_m, age, by = "Category")
df_c <- df_c[df_c$Fusion_per_1000_cases > 0 & df_c$Incidence_Rate_per_100k > 0, ]
df_c$Rarity      <- factor(df_c$Rarity, levels = rarity_levels)
df_c$Data_Source <- factor(df_c$Data_Source, levels = source_levels)

lf_c <- log10(df_c$Fusion_per_1000_cases)
df_c$Resid_Fusion <- residuals(lm(lf_c ~ df_c$Median_Age))

kw_c <- kruskal.test(Resid_Fusion ~ Rarity, data = df_c)
pw_c <- pairwise.wilcox.test(df_c$Resid_Fusion, df_c$Rarity,
                              p.adjust.method = "BH", exact = FALSE)
pmat <- pw_c$p.value
get_p <- function(m, a, b) { v <- m[a, b]; if (is.na(v)) v <- m[b, a]; v }
p_cr <- get_p(pmat, "Rare (1-6/100k)",     "Common (>=6/100k)")
p_cu <- get_p(pmat, "Ultra Rare (<1/100k)", "Common (>=6/100k)")
p_ru <- get_p(pmat, "Ultra Rare (<1/100k)", "Rare (1-6/100k)")

cat(sprintf("[figure1c] KW p=%.4g; C vs R p=%.4g, C vs U p=%.4g, R vs U p=%.4g\n",
            kw_c$p.value, p_cr, p_cu, p_ru))

y_top_c <- max(df_c$Resid_Fusion)
y_rng_c <- diff(range(df_c$Resid_Fusion))

set.seed(42)
p1c <- ggplot(df_c, aes(x = Rarity, y = Resid_Fusion)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_violin(aes(fill = Rarity), alpha = 0.35, color = "black",
              linewidth = 0.6, trim = FALSE, scale = "width") +
  geom_boxplot(width = 0.12, fill = "white", color = "black",
               linewidth = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = Rarity, shape = Data_Source),
              width = 0.12, height = 0, alpha = 0.85, size = 3.6) +
  geom_signif(
    comparisons = list(c("Common (>=6/100k)", "Rare (1-6/100k)"),
                       c("Rare (1-6/100k)", "Ultra Rare (<1/100k)"),
                       c("Common (>=6/100k)", "Ultra Rare (<1/100k)")),
    annotations = c(fmt_p(p_cr), fmt_p(p_ru), fmt_p(p_cu)),
    y_position  = c(y_top_c + 0.25 * y_rng_c,
                    y_top_c + 0.25 * y_rng_c,
                    y_top_c + 0.50 * y_rng_c),
    tip_length = 0.01, textsize = 5.4, family = FONT, color = "black"
  ) +
  scale_color_manual(values = rarity_colors) +
  scale_fill_manual(values  = rarity_colors) +
  scale_shape_manual(values = source_shapes) +
  labs(
    title = sprintf("Fusion density (age-adjusted) by rarity tier (Kruskal-Wallis p = %.3g)",
                    kw_c$p.value),
    x = NULL,
    y = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
    color = NULL, fill = NULL, shape = NULL
  ) +
  guides(fill = "none", color = "none") +
  theme_bw(base_family = FONT, base_size = 14) +
  theme(
    plot.title           = element_text(face = "bold", size = 18, color = "black"),
    axis.text.x          = element_text(size = 15, color = "black"),
    axis.text.y          = element_text(size = 15, color = "black"),
    axis.title.y         = element_text(size = 16, color = "black"),
    legend.text          = element_text(size = 15, color = "black"),
    legend.position      = c(0.02, 0.02),
    legend.justification = c(0, 0)
  )
save_fig(p1c, "figure1c", 9.6, 8)

# ── Figure 1d — Scatter: age-adjusted fusion density by tumor type ─────────────
df_d <- merge(mit_m, age, by = "Category")
df_d <- merge(df_d, tt, by = "Category")
df_d <- df_d[df_d$Fusion_per_1000_cases > 0 & df_d$Incidence_Rate_per_100k > 0, ]
df_d$Tumor_Type  <- factor(df_d$Tumor_Type, levels = c("Solid", "Blood"))
df_d$Data_Source <- factor(df_d$Data_Source, levels = source_levels)

lf_d  <- log10(df_d$Fusion_per_1000_cases)
li_d  <- log10(df_d$Incidence_Rate_per_100k)
df_d$Resid_Fusion <- residuals(lm(lf_d ~ df_d$Median_Age))

ct_all <- cor.test(li_d, df_d$Resid_Fusion, method = "pearson")
stats_tt <- lapply(levels(df_d$Tumor_Type), function(g) {
  sub <- df_d[df_d$Tumor_Type == g, ]
  ct  <- cor.test(log10(sub$Incidence_Rate_per_100k), sub$Resid_Fusion, method = "pearson")
  data.frame(Tumor_Type = g, r = ct$estimate, p = ct$p.value,
             ci_lo = ct$conf.int[1], ci_hi = ct$conf.int[2])
})
stats_tt <- do.call(rbind, stats_tt)

label_solid <- sprintf("Solid: r=%.2f [%.2f,%.2f], p=%.3g",
  stats_tt$r[stats_tt$Tumor_Type == "Solid"],
  stats_tt$ci_lo[stats_tt$Tumor_Type == "Solid"],
  stats_tt$ci_hi[stats_tt$Tumor_Type == "Solid"],
  stats_tt$p[stats_tt$Tumor_Type == "Solid"])
label_blood <- sprintf("Blood: r=%.2f [%.2f,%.2f], p=%.3g",
  stats_tt$r[stats_tt$Tumor_Type == "Blood"],
  stats_tt$ci_lo[stats_tt$Tumor_Type == "Blood"],
  stats_tt$ci_hi[stats_tt$Tumor_Type == "Blood"],
  stats_tt$p[stats_tt$Tumor_Type == "Blood"])

title_d <- sprintf("Fusion events (age-adjusted) vs incidence, by tumor type (r = %.2f [%.2f, %.2f], p = %.3g)",
                   ct_all$estimate, ct_all$conf.int[1], ct_all$conf.int[2], ct_all$p.value)

p1d <- ggplot(df_d, aes(x = Incidence_Rate_per_100k, y = Resid_Fusion,
                         color = Tumor_Type, shape = Data_Source)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_point(alpha = 0.8, size = 2.2) +
  geom_text_repel(aes(label = Category), size = 2.5, family = FONT,
                  max.overlaps = Inf, segment.size = 0.2, segment.alpha = 0.4,
                  box.padding = 0.25, min.segment.length = 0) +
  geom_smooth(aes(x = Incidence_Rate_per_100k, y = Resid_Fusion,
                  group = Tumor_Type, color = Tumor_Type),
              method = "lm", se = FALSE, linewidth = 1) +
  scale_x_log10() +
  scale_color_manual(values = c("Solid" = "#2ca02c", "Blood" = "#9467bd")) +
  scale_shape_manual(values = source_shapes) +
  annotate("text", x = Inf, y = Inf, label = label_solid,
           hjust = 1.05, vjust = 1.5, color = "#2ca02c",
           size = 4.3, fontface = "bold", family = FONT) +
  annotate("text", x = Inf, y = Inf, label = label_blood,
           hjust = 1.05, vjust = 3.0, color = "#9467bd",
           size = 4.3, fontface = "bold", family = FONT) +
  labs(title = title_d,
       x = "SEER age-adjusted incidence rate (per 100,000/yr)",
       y = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
       color = NULL, shape = NULL) +
  theme_bw(base_family = FONT, base_size = 12) +
  theme(
    plot.title           = element_text(face = "bold"),
    legend.position      = c(0.02, 0.02),
    legend.justification = c(0, 0),
    legend.background    = element_rect(fill = alpha("white", 0.6), color = NA)
  )
save_fig(p1d, "figure1d", 9.5, 7.5)

# ── Figure 1e — Violin: age-adjusted fusion density by tumor type ──────────────
df_e <- merge(mit_m, age, by = "Category")
df_e <- merge(df_e, tt, by = "Category")
df_e <- df_e[df_e$Fusion_per_1000_cases > 0, ]
df_e$Tumor_Type  <- factor(df_e$Tumor_Type, levels = c("Solid", "Blood"))
df_e$Data_Source <- factor(df_e$Data_Source, levels = source_levels)

lf_e <- log10(df_e$Fusion_per_1000_cases)
df_e$Resid_Fusion <- residuals(lm(lf_e ~ df_e$Median_Age))

kw_e <- kruskal.test(Resid_Fusion ~ Tumor_Type, data = df_e)
wt_e <- wilcox.test(Resid_Fusion ~ Tumor_Type, data = df_e, exact = FALSE)
cat(sprintf("[figure1e] Wilcoxon Solid vs Blood p=%.4g\n", wt_e$p.value))

y_top_e <- max(df_e$Resid_Fusion)
y_rng_e <- diff(range(df_e$Resid_Fusion))

set.seed(42)
p1e <- ggplot(df_e, aes(x = Tumor_Type, y = Resid_Fusion)) +
  geom_hline(yintercept = 0, colour = "grey80", linewidth = 0.4) +
  geom_violin(aes(fill = Tumor_Type), alpha = 0.35, color = "black",
              linewidth = 0.6, trim = FALSE, scale = "width") +
  geom_boxplot(width = 0.12, fill = "white", color = "black",
               linewidth = 0.6, outlier.shape = NA) +
  geom_jitter(aes(color = Tumor_Type, shape = Data_Source),
              width = 0.12, height = 0, alpha = 0.85, size = 3.6) +
  geom_signif(
    comparisons = list(c("Solid", "Blood")),
    annotations = fmt_p(wt_e$p.value),
    y_position  = y_top_e + 0.25 * y_rng_e,
    tip_length = 0.01, textsize = 5.4, family = FONT, color = "black"
  ) +
  scale_color_manual(values = c("Solid" = "#2ca02c", "Blood" = "#9467bd")) +
  scale_fill_manual(values  = c("Solid" = "#2ca02c", "Blood" = "#9467bd")) +
  scale_shape_manual(values = source_shapes) +
  labs(
    title = sprintf("Fusion density (age-adjusted) by tumor type\n(Kruskal-Wallis p = %.3g)", kw_e$p.value),
    x = NULL, y = "Fusion residual (log10 fusions/1,000 cases/samples, age-adjusted)",
    color = NULL, fill = NULL, shape = NULL
  ) +
  guides(fill = "none", color = "none") +
  theme_bw(base_family = FONT, base_size = 14) +
  theme(
    plot.title           = element_text(face = "bold", size = 18, color = "black"),
    axis.text.x          = element_text(size = 15, color = "black"),
    axis.text.y          = element_text(size = 15, color = "black"),
    axis.title.y         = element_text(size = 16, color = "black"),
    legend.text          = element_text(size = 15, color = "black"),
    legend.position      = c(0.02, 0.02),
    legend.justification = c(0, 0)
  )
save_fig(p1e, "figure1e", 6.2, 8)

cat("\nFigures 1c, 1d, 1e saved to", out_dir, "\n")
