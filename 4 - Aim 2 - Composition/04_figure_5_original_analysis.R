## =========================================================
## AIM 2 - DESeq2 + combined DESeq-enriched heatmap + volcano plots
## =========================================================

# This is the original Figure 5 analysis retained for reproducibility.
# It is not called by run_all.R because the final figure was manually formatted.

source(file.path("0 - Metadata Processing", "00_setup.R"))
figure_5_output <- output_paths$aim2
dir.create(figure_5_output, recursive = TRUE, showWarnings = FALSE)


library(tidyverse)
library(phyloseq)
library(DESeq2)
library(ggrepel)
library(patchwork)

## ---------------------------------------------------------
## 0. Load genus-level phyloseq object
## ---------------------------------------------------------

ps_glom <- readRDS(file.path(constant_paths$phyloseq, "ps_glom.rds"))

# Quick check – should include bmi_category and country
sample_variables(ps_glom)

## =========================================================
## 1. DESeq2: Obese vs Healthy, Overweight vs Healthy
##    with pre-filtering and normal_weight as reference
## =========================================================

# Build DESeqDataSet
dds <- phyloseq_to_deseq2(ps_glom, ~ bmi_category)

# Set reference level BEFORE running DESeq
dds$bmi_category <- relevel(dds$bmi_category, ref = "normal_weight")

# Prefilter: keep genera with at least 10 total counts across all samples
cts  <- counts(dds)
keep <- rowSums(cts) >= 10
dds  <- dds[keep, ]

# Run DESeq with poscounts (handles zeros better)
dds <- DESeq(dds, sfType = "poscounts")

# Extract contrasts
res_obese <- results(dds, contrast = c("bmi_category", "obese",      "normal_weight"))
res_over  <- results(dds, contrast = c("bmi_category", "overweight", "normal_weight"))

## ---------------------------------------------------------
## 2. Add Genus info + define significant genera
## ---------------------------------------------------------

tax_df <- as.data.frame(tax_table(ps_glom)) %>%
  rownames_to_column("OTU") %>%
  mutate(
    # remove "g__" prefix
    Genus = ifelse(
      is.na(Genus),
      Genus,
      gsub("^g__", "", Genus)
    ),
    # shorten Eubacterium label
    Genus = gsub("^\\[Eubacterium\\]_eligens_group$",
                 "E. eligens group",
                 Genus),
    # replace underscores with spaces for nicer plotting
    Genus = gsub("_", " ", Genus)
  )

res_obese_df <- as.data.frame(res_obese) %>%
  rownames_to_column("OTU") %>%
  left_join(tax_df[, c("OTU", "Genus")], by = "OTU")

res_over_df <- as.data.frame(res_over) %>%
  rownames_to_column("OTU") %>%
  left_join(tax_df[, c("OTU", "Genus")], by = "OTU")

# Replace NA padj with 1 (for plotting / filtering)
res_obese_df$padj[is.na(res_obese_df$padj)] <- 1
res_over_df$padj[is.na(res_over_df$padj)]   <- 1

# Significant genera: padj < 0.05 & |LFC| > 1
sig_obese <- res_obese_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 1)

sig_over <- res_over_df %>%
  filter(padj < 0.05, abs(log2FoldChange) > 1)

sig_obese_genera <- sig_obese %>%
  pull(Genus) %>%
  unique() %>%
  na.omit()

sig_over_genera <- sig_over %>%
  pull(Genus) %>%
  unique() %>%
  na.omit()

# Union of enriched genera from both contrasts
enriched_genera_all <- sort(unique(c(sig_obese_genera, sig_over_genera)))

## ---------------------------------------------------------
## 3. Mean relative-abundance table (Genus × BMI × Country)
## ---------------------------------------------------------

# Relative-abundance phyloseq
ps_glom_rel <- transform_sample_counts(ps_glom, function(x) x / sum(x))

# Taxonomy (Genus)
tax_long <- tax_df[, c("OTU", "Genus")]

# Metadata
meta_raw <- data.frame(sample_data(ps_glom_rel))
meta_raw$SampleID <- rownames(meta_raw)

meta <- meta_raw %>%
  select(SampleID, bmi_category, country)

# Long-format relative abundance
abund_rel <- as(otu_table(ps_glom_rel), "matrix")
if (!taxa_are_rows(ps_glom_rel)) {
  abund_rel <- t(abund_rel)
}

abund_df <- abund_rel %>%
  as.data.frame() %>%
  rownames_to_column("OTU") %>%
  pivot_longer(
    cols      = -OTU,
    names_to  = "SampleID",
    values_to = "rel_abund"
  )

# Join everything
long_df <- abund_df %>%
  left_join(tax_long, by = "OTU") %>%
  left_join(meta,    by = "SampleID") %>%
  filter(!is.na(country))          # drop NA country if any

# Mean relative abundance per Genus × BMI × Country
genus_bmi_country_means <- long_df %>%
  group_by(Genus, bmi_category, country) %>%
  summarise(
    mean_rel_abundance = mean(rel_abund, na.rm = TRUE),
    n_samples          = dplyr::n(),
    .groups            = "drop"
  )

## ---------------------------------------------------------
## 4. Define genus groups (Obese-only / Overweight-only / Shared)
## ---------------------------------------------------------

genus_groups <- tibble(
  Genus = enriched_genera_all
) %>%
  mutate(
    group = case_when(
      Genus %in% sig_obese_genera & Genus %in% sig_over_genera ~ "Shared obese & overweight",
      Genus %in% sig_obese_genera                              ~ "Obese-enriched only",
      Genus %in% sig_over_genera                               ~ "Overweight-enriched only",
      TRUE                                                     ~ "Other"
    )
  )

# For plotting, we only care about these three labels
group_levels <- c("Obese-enriched only",
                  "Overweight-enriched only",
                  "Shared obese & overweight")

## ---------------------------------------------------------
## 5. Order genera within each group (for nicer heatmap)
## ---------------------------------------------------------

genus_order_tbl <- genus_bmi_country_means %>%
  filter(Genus %in% enriched_genera_all) %>%
  left_join(genus_groups, by = "Genus") %>%
  group_by(group, Genus) %>%
  summarise(
    overall_mean = mean(mean_rel_abundance),
    .groups      = "drop"
  ) %>%
  mutate(
    group = factor(group, levels = group_levels)
  ) %>%
  arrange(group, desc(overall_mean))

genus_levels <- genus_order_tbl$Genus

## Save a snapshot of the current genus → group assignments so the heatmap's
## side bar is auditable from a CSV (handy when comparing against an older
## DESeq run that produced a different classification).
genus_order_tbl %>%
  mutate(plot_row = rev(seq_len(nrow(genus_order_tbl)))) %>%
  select(plot_row, Genus, group, overall_mean) %>%
  write.csv(
    file.path(figure_5_output, "heatmap_genus_groups.csv"),
    row.names = FALSE
  )

## ---------------------------------------------------------
## 6. Build heat_df (this is what the plot uses)
## ---------------------------------------------------------

eps <- 1e-6

heat_df <- genus_bmi_country_means %>%
  filter(Genus %in% enriched_genera_all) %>%
  left_join(genus_groups, by = "Genus") %>%
  mutate(
    group = factor(group, levels = group_levels),
    Genus = factor(Genus, levels = genus_levels),
    bmi_category = factor(
      bmi_category,
      levels = c("normal_weight", "overweight", "obese")
    ),
    # Pretty facet labels
    bmi_label = factor(
      recode(
        as.character(bmi_category),
        "normal_weight" = "Normal Weight",
        "overweight"    = "Overweight",
        "obese"         = "Obese"
      ),
      levels = c("Normal Weight", "Overweight", "Obese")
    ),
    country = factor(
      country,
      levels = c("argentina", "canada", "colombia",
                 "scotland", "spain", "usa")
    ),
    log10_mean_rel = log10(mean_rel_abundance + eps)
  )

## ---------------------------------------------------------
## 7. Compute row indices (for possible separators)
## ---------------------------------------------------------

row_index <- tibble(
  Genus = genus_levels,
  row   = seq_along(genus_levels)
) %>%
  left_join(select(genus_groups, Genus, group), by = "Genus") %>%
  mutate(group = factor(group, levels = group_levels))

## ---------------------------------------------------------
## 8. Final combined heatmap
## ---------------------------------------------------------

p_heatmap_main <- ggplot(heat_df,
                     aes(x = country,
                         y = Genus,
                         fill = log10_mean_rel)) +
  geom_tile(color = "grey90") +
  scale_fill_distiller(
    palette   = "Spectral",
    direction = -1,
    name      = expression(atop(log[10], "relative abundance"))
  ) +
  scale_x_discrete(
    labels = c(
      "argentina" = "Argentina",
      "canada"    = "Canada",
      "colombia"  = "Colombia",
      "scotland"  = "Scotland",
      "spain"     = "Spain",
      "usa"       = "United States"
    ),
    expand = c(0, 0)
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  facet_grid(. ~ bmi_label) +
  labs(
    x = "Country",
    y = NULL
  ) +
  theme_minimal(base_size = 14) +
  theme(
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.text.y      = element_text(face = "italic"),
    panel.grid       = element_blank(),
    panel.spacing.x  = unit(0.4, "lines"),
    strip.background = element_rect(fill = "grey20", colour = NA),
    strip.text.x     = element_text(face = "bold", color = "white"),
    plot.margin      = margin(t = 10, r = 20, b = 10, l = 0)
  )


## ---------------------------------------------------------
## 8b. Genus-group side annotation bar
## ---------------------------------------------------------

# Pretty labels for the legend (Obese-/Overweight-/Both-specific)
genus_side_df <- tibble(Genus = factor(genus_levels, levels = genus_levels)) %>%
  left_join(genus_groups, by = "Genus") %>%
  mutate(
    group_pretty = factor(
      recode(
        as.character(group),
        "Obese-enriched only"       = "Obese-specific",
        "Overweight-enriched only"  = "Overweight-specific",
        "Shared obese & overweight" = "Obese and overweight"
      ),
      levels = c("Obese-specific",
                 "Overweight-specific",
                 "Obese and overweight")
    )
  )

group_colors <- c(
  "Obese-specific"       = "#1B9E77",
  "Overweight-specific"  = "#7570B3",
  "Obese and overweight" = "#E6AB02"
)

p_heatmap_side <- ggplot(genus_side_df,
                         aes(x = 1, y = Genus, fill = group_pretty)) +
  geom_tile() +
  scale_fill_manual(
    name   = "Differentially abundant vs normal in",
    values = group_colors
  ) +
  scale_y_discrete(expand = c(0, 0)) +
  scale_x_continuous(expand = c(0, 0)) +
  theme_void() +
  theme(
    legend.position = "right",
    legend.title    = element_text(size = 11, face = "bold"),
    legend.text     = element_text(size = 11),
    plot.margin     = margin(t = 10, r = 0, b = 10, l = 5)
  )


## ---------------------------------------------------------
## 8c. Compose final heatmap (side bar | heatmap, shared legends)
## ---------------------------------------------------------

p_combined <- p_heatmap_side + p_heatmap_main +
  plot_layout(widths = c(0.03, 1), guides = "collect") &
  theme(legend.box = "vertical")

p_combined
ggsave(file.path(figure_5_output, "heatmap.png"),
       p_combined, width = 12, height = 7, dpi = 600)


## =========================================================
## 9. Volcano Plots
## =========================================================

## ---- volcano plot for obese vs normal ----
res_obese_volc <- res_obese_df %>%
  mutate(
    sig = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Enriched in Obese",
      padj < 0.05 & log2FoldChange < -1 ~ "Enriched in Normal Weight",
      padj < 0.05                        ~ "Significant (small effect)",
      TRUE                               ~ "Not Significant"
    )
  )

res_obese_volc$sig <- factor(
  res_obese_volc$sig,
  levels = c("Enriched in Obese",
             "Enriched in Normal Weight",
             "Significant (small effect)",
             "Not Significant")
)

label_obese <- res_obese_volc %>%
  filter(sig != "Not Significant") %>%
  arrange(padj) %>%
  slice_head(n = 10)

obese_normal_volcano <- ggplot(res_obese_volc,
       aes(x = log2FoldChange,
           y = -log10(padj),
           colour = sig)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
  geom_text_repel(data = label_obese,
                  aes(label = Genus),
                  size = 3,
                  max.overlaps = 15,
                  box.padding = 0.4,
                  show.legend = FALSE) +
  scale_colour_manual(
    name = "Significance",
    values = c(
      "Enriched in Obese"           = "#E41A1C",
      "Enriched in Normal Weight"   = "#377EB8",
      "Significant (small effect)"  = "#984EA3",
      "Not Significant"             = "gray70"
    )
  ) +
  labs(
    x = expression(log[2]~"Fold Change (Obese / Normal)"),
    y = expression(-log[10]~"(p-adj)")
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    axis.text = element_text(size = 12, color = "black"),
    legend.position = c(0.25, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3)
  )

obese_normal_volcano
ggsave(file.path(figure_5_output, "obese_normal_volcano.png"), obese_normal_volcano, width = 10, height = 10, dpi = 600)


## ---- volcano plot for overweight vs normal ----
res_over_volc <- res_over_df %>%
  mutate(
    sig = case_when(
      padj < 0.05 & log2FoldChange > 1  ~ "Enriched in Overweight",
      padj < 0.05 & log2FoldChange < -1 ~ "Enriched in Normal Weight",
      padj < 0.05                        ~ "Significant (small effect)",
      TRUE                               ~ "Not Significant"
    )
  )

res_over_volc$sig <- factor(
  res_over_volc$sig,
  levels = c("Enriched in Overweight",
             "Enriched in Normal Weight",
             "Significant (small effect)",
             "Not Significant")
)

label_over <- res_over_volc %>%
  filter(sig != "Not Significant") %>%
  arrange(padj) %>%
  slice_head(n = 10)

overweight_normal_volcano <- ggplot(res_over_volc,
       aes(x = log2FoldChange,
           y = -log10(padj),
           colour = sig)) +
  geom_point(alpha = 0.6, size = 2) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "gray50") +
  geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "gray50") +
  geom_text_repel(data = label_over,
                  aes(label = Genus),
                  size = 3, max.overlaps = 20,
                  show.legend = FALSE) +
  scale_colour_manual(
    name = "Significance",
    values = c(
      "Enriched in Overweight"      = "#E41A1C",
      "Enriched in Normal Weight"   = "#377EB8",
      "Significant (small effect)"  = "#984EA3",
      "Not Significant"             = "gray70"
    )
  ) +
  labs(
    x = expression(log[2]~"Fold Change (Overweight / Normal)"),
    y = expression(-log[10]~"(p-adj)")
  ) +
  theme_classic(base_size = 14) +
  theme(
    axis.line = element_blank(),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8),
    axis.ticks = element_line(color = "black", linewidth = 0.8),
    axis.text = element_text(size = 12, color = "black"),
    legend.position = c(0.02, 0.98),
    legend.justification = c(0, 1),
    legend.background = element_rect(fill = "white", color = "black", linewidth = 0.3)
  )

overweight_normal_volcano
ggsave(file.path(figure_5_output, "overweight_normal_volcano.png"), overweight_normal_volcano, width = 10, height = 10, dpi = 600)
