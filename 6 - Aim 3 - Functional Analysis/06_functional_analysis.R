# Aim 3: PICRUSt2-predicted functional analysis.

source(file.path("0 - Metadata Processing", "00_setup.R"))

paths <- list(
  data_root = constant_paths$picrust2,
  output_root = output_paths$aim3,
  table_root = file.path(output_paths$aim3, "tables"),
  figure_root = file.path(output_paths$aim3, "figures"),
  log_root = file.path(output_paths$aim3, "logs")
)
ensure_output_dirs(paths)

run_functional <- function(paths) {
  require_packages(c(
    "ashr", "cowplot", "DESeq2", "dplyr", "ggplot2", "ggtext", "phyloseq", "readr",
    "scales", "stringr", "tibble", "vegan", "viridis"
  ))

  pathway_data <- readr::read_tsv(
    file.path(paths$data_root, "path_abun_unstrat.tsv.gz"),
    show_col_types = FALSE
  )
  pathway_annotations <- readr::read_csv(
    file.path(paths$data_root, "metacyc_pathways_info.csv"),
    show_col_types = FALSE
  ) |>
    dplyr::select(pathway, description) |>
    dplyr::distinct(pathway, .keep_all = TRUE)
  metadata_raw <- readRDS(
    file.path(constant_paths$metadata, "merged_wrangled_metadata.rds")
  )

  pathway_matrix <- pathway_data |>
    tibble::column_to_rownames("pathway") |>
    as.matrix()
  common_samples <- intersect(colnames(pathway_matrix), metadata_raw$`sample-id`)
  pathway_matrix <- pathway_matrix[, common_samples, drop = FALSE]
  metadata <- metadata_raw |>
    dplyr::filter(`sample-id` %in% common_samples) |>
    dplyr::arrange(match(`sample-id`, common_samples)) |>
    tibble::column_to_rownames("sample-id") |>
    as.data.frame()
  metadata$bmi_category <- factor(
    metadata$bmi_category,
    levels = c("normal_weight", "overweight", "obese")
  )
  metadata$country <- factor(
    metadata$country,
    levels = c("argentina", "canada", "colombia", "scotland", "spain", "usa")
  )

  prevalence <- rowSums(pathway_matrix > 0) / ncol(pathway_matrix)
  total_counts <- rowSums(pathway_matrix)
  keep_pathways <- names(prevalence)[prevalence >= 0.10 & total_counts >= 10]
  pathway_matrix <- pathway_matrix[keep_pathways, , drop = FALSE]

  ps_function <- phyloseq::phyloseq(
    phyloseq::otu_table(pathway_matrix, taxa_are_rows = TRUE),
    phyloseq::sample_data(metadata)
  )
  ps_function_relative <- phyloseq::transform_sample_counts(
    ps_function,
    function(counts) counts / sum(counts)
  )
  bray <- phyloseq::distance(ps_function_relative, method = "bray")
  bray_matrix <- as.matrix(bray)
  permutation_metadata <- data.frame(phyloseq::sample_data(ps_function_relative))

  set.seed(475)
  global_result <- vegan::adonis2(
    bray ~ country + bmi_category + country:bmi_category,
    data = permutation_metadata,
    permutations = 999,
    by = "terms"
  ) |>
    as.data.frame() |>
    tibble::rownames_to_column("term") |>
    dplyr::filter(term %in% c("country", "bmi_category", "country:bmi_category")) |>
    dplyr::rename(F_stat = F, p_raw = `Pr(>F)`) |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    )
  write_output_table(global_result, paths, "tables/functional_permanova_global.csv")

  interaction_result <- global_result |>
    dplyr::filter(term == "country:bmi_category")
  write_output_table(
    interaction_result,
    paths,
    "tables/functional_permanova_interaction.csv"
  )

  set.seed(475)
  country_results <- lapply(levels(metadata$country), function(cntry) {
    country_data <- permutation_metadata[permutation_metadata$country == cntry, , drop = FALSE]
    country_distance <- stats::as.dist(
      bray_matrix[rownames(country_data), rownames(country_data)]
    )
    bmi_counts <- table(country_data$bmi_category)
    result <- vegan::adonis2(
      country_distance ~ bmi_category,
      data = country_data,
      permutations = 999,
      by = "margin"
    )
    tibble::tibble(
      country = cntry,
      n = nrow(country_data),
      n_normal = as.numeric(bmi_counts["normal_weight"]),
      n_overweight = as.numeric(bmi_counts["overweight"]),
      n_obese = as.numeric(bmi_counts["obese"]),
      R2 = as.numeric(result["bmi_category", "R2"]),
      F_stat = as.numeric(result["bmi_category", "F"]),
      p_raw = as.numeric(result["bmi_category", "Pr(>F)"])
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    ) |>
    dplyr::arrange(country)
  write_output_table(country_results, paths, "tables/functional_permanova_by_country.csv")

  set.seed(475)
  bmi_results <- lapply(levels(metadata$bmi_category), function(bmi_group) {
    bmi_data <- permutation_metadata[
      permutation_metadata$bmi_category == bmi_group,
      ,
      drop = FALSE
    ]
    bmi_distance <- stats::as.dist(
      bray_matrix[rownames(bmi_data), rownames(bmi_data)]
    )
    result <- vegan::adonis2(
      bmi_distance ~ country,
      data = bmi_data,
      permutations = 999,
      by = "margin"
    )
    tibble::tibble(
      bmi_category = bmi_group,
      n = nrow(bmi_data),
      R2 = as.numeric(result["country", "R2"]),
      F_stat = as.numeric(result["country", "F"]),
      p_raw = as.numeric(result["country", "Pr(>F)"])
    )
  }) |>
    dplyr::bind_rows() |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    )
  write_output_table(bmi_results, paths, "tables/functional_permanova_by_bmi.csv")

  count_matrix <- round(pathway_matrix)
  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = count_matrix,
    colData = metadata,
    design = ~country + bmi_category
  )
  dds <- dds[rowSums(DESeq2::counts(dds) >= 10) >= 10, ]
  dds <- DESeq2::DESeq(dds, quiet = TRUE)

  pathway_lookup <- stats::setNames(
    pathway_annotations$description,
    pathway_annotations$pathway
  )
  extract_contrast <- function(group, label) {
    result <- DESeq2::results(
      dds,
      contrast = c("bmi_category", group, "normal_weight"),
      alpha = 0.05
    )
    result <- DESeq2::lfcShrink(
      dds,
      contrast = c("bmi_category", group, "normal_weight"),
      type = "ashr",
      res = result
    )
    result |>
      as.data.frame() |>
      tibble::rownames_to_column("pathway") |>
      dplyr::mutate(
        description = pathway_lookup[pathway],
        comparison = label,
        notable = !is.na(padj) & padj < 0.05 & abs(log2FoldChange) > 1
      ) |>
      dplyr::select(
        pathway, description, comparison, baseMean, log2FoldChange,
        lfcSE, pvalue, padj, notable
      )
  }

  functional_contrasts <- dplyr::bind_rows(
    extract_contrast("obese", "Obese vs Normal Weight"),
    extract_contrast("overweight", "Overweight vs Normal Weight")
  ) |>
    dplyr::arrange(comparison, padj)
  write_output_table(functional_contrasts, paths, "tables/functional_deseq2.csv")

  make_functional_volcano <- function(comparison_label, title) {
    functional_contrasts |>
      dplyr::filter(comparison == comparison_label) |>
      dplyr::mutate(
        significance = dplyr::case_when(
          !is.na(padj) & padj < 0.05 & log2FoldChange > 1 ~ "Enriched in Higher BMI",
          !is.na(padj) & padj < 0.05 & log2FoldChange < -1 ~ "Enriched in Normal Weight",
          !is.na(padj) & padj < 0.05 ~ "Significant (small effect)",
          TRUE ~ "Not Significant"
        )
      ) |>
      ggplot2::ggplot(ggplot2::aes(x = log2FoldChange, y = -log10(padj), color = significance)) +
      ggplot2::geom_point(alpha = 0.6, size = 1.5, na.rm = TRUE) +
      ggplot2::geom_vline(xintercept = c(-1, 1), linetype = "dashed", color = "grey50") +
      ggplot2::geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey50") +
      ggplot2::scale_color_manual(
        name = "Significance",
        values = c(
          "Enriched in Higher BMI" = "#E41A1C",
          "Enriched in Normal Weight" = "#377EB8",
          "Significant (small effect)" = "#984EA3",
          "Not Significant" = "grey70"
        )
      ) +
      ggplot2::labs(
        title = title,
        x = expression(log[2] * " fold change"),
        y = expression(-log[10] * "(p-adj)")
      ) +
      ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
      ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5))
  }

  supplemental_functional_figure <- cowplot::plot_grid(
    make_functional_volcano("Overweight vs Normal Weight", "Overweight vs Normal Weight"),
    make_functional_volcano("Obese vs Normal Weight", "Obese vs Normal Weight"),
    ncol = 2,
    labels = c("A", "B"),
    label_size = 16,
    label_fontface = "bold"
  )
  save_output_plot(
    supplemental_functional_figure,
    paths,
    "figures/Supplemental_Figure_2.png",
    width = 16,
    height = 8
  )

  notable_pathways <- functional_contrasts |>
    dplyr::filter(notable) |>
    dplyr::distinct(pathway) |>
    dplyr::pull(pathway)
  if (length(notable_pathways) == 0L) {
    stop("No pathways met the declared DESeq2 thresholds.", call. = FALSE)
  }

  relative_matrix <- as(phyloseq::otu_table(ps_function_relative), "matrix")
  relative_matrix <- relative_matrix[notable_pathways, , drop = FALSE]
  correlation_metadata <- data.frame(phyloseq::sample_data(ps_function_relative))
  correlation_metadata$bmi <- as.numeric(correlation_metadata$bmi)

  calculate_country_correlations <- function(cntry) {
    sample_ids <- rownames(correlation_metadata)[correlation_metadata$country == cntry]
    bmi <- correlation_metadata[sample_ids, "bmi"]
    lapply(rownames(relative_matrix), function(pathway) {
      abundance <- relative_matrix[pathway, sample_ids]
      valid <- !is.na(abundance) & !is.na(bmi)
      test <- suppressWarnings(stats::cor.test(
        abundance[valid],
        bmi[valid],
        method = "spearman",
        exact = FALSE
      ))
      tibble::tibble(
        country = cntry,
        pathway,
        description = pathway_lookup[pathway],
        n = sum(valid),
        rho = as.numeric(test$estimate),
        p_raw = test$p.value
      )
    }) |>
      dplyr::bind_rows() |>
      dplyr::mutate(
        p_adj = bh_adjust(p_raw),
        significant = !is.na(p_adj) & p_adj < 0.05
      )
  }

  correlations <- lapply(levels(metadata$country), calculate_country_correlations) |>
    dplyr::bind_rows() |>
    dplyr::arrange(country, p_adj)
  write_output_table(correlations, paths, "tables/functional_pathway_correlations.csv")

  country_labels <- c(
    argentina = "Argentina", canada = "Canada", colombia = "Colombia",
    scotland = "Scotland", spain = "Spain", usa = "United States"
  )
  bmi_labels <- c(
    normal_weight = "Normal Weight", overweight = "Overweight", obese = "Obese"
  )

  functional_ordination <- phyloseq::ordinate(
    ps_function_relative,
    method = "PCoA",
    distance = bray
  )
  pcoa_data <- phyloseq::plot_ordination(
    ps_function_relative,
    functional_ordination,
    justDF = TRUE
  )
  eigenvalues <- functional_ordination$values$Eigenvalues
  variance_explained <- round(100 * eigenvalues / sum(eigenvalues), 2)
  pcoa_annotations <- country_results |>
    dplyr::mutate(
      label = paste0(
        "R² = ", format_stat(R2, 3),
        ", p-adj = ", format_stat(p_adj, 3)
      )
    )
  x_range <- range(pcoa_data$Axis.1, na.rm = TRUE)
  y_range <- range(pcoa_data$Axis.2, na.rm = TRUE)
  pcoa_annotations$x <- x_range[1] + 0.02 * diff(x_range)
  pcoa_annotations$y <- y_range[2] - 0.05 * diff(y_range)

  pcoa_figure <- ggplot2::ggplot(
    pcoa_data,
    ggplot2::aes(x = Axis.1, y = Axis.2, color = bmi_category)
  ) +
    ggplot2::geom_point(size = 3.0, alpha = 0.7) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = bmi_category),
      linewidth = 0.8,
      type = "norm",
      alpha = 0.7
    ) +
    ggplot2::geom_text(
      data = pcoa_annotations,
      ggplot2::aes(x = x, y = y, label = label),
      inherit.aes = FALSE,
      hjust = 0,
      size = 3.2,
      color = "black"
    ) +
    ggplot2::facet_wrap(~country, labeller = ggplot2::labeller(country = country_labels)) +
    viridis::scale_color_viridis(discrete = TRUE, option = "D", labels = bmi_labels) +
    ggplot2::labs(
      x = paste0("PC1 (", variance_explained[1], "%)"),
      y = paste0("PC2 (", variance_explained[2], "%)"),
      color = NULL
    ) +
    ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
    ggplot2::theme(
      strip.background = ggplot2::element_rect(fill = "grey20", color = NA),
      strip.text = ggplot2::element_text(color = "white", face = "bold")
    )

  format_pathway_label <- function(description) {
    display_text <- gsub("_-Ketoadipate", "β-Ketoadipate", description, fixed = TRUE)
    display_text <- gsub("_Ketoadipate", "β-Ketoadipate", display_text, fixed = TRUE)
    protected_text <- gsub(
      "Chlamydomonas reinhardtii", "Chlamydomonas reinhardtii", display_text, fixed = TRUE
    )
    protected_text <- gsub("B. subtilis", "B. subtilis", protected_text, fixed = TRUE)
    wrapped_text <- stringr::str_wrap(protected_text, width = 38)
    formatted_text <- gsub(
      "Chlamydomonas reinhardtii", "<i>Chlamydomonas&nbsp;reinhardtii</i>",
      wrapped_text,
      fixed = TRUE
    )
    formatted_text <- gsub(
      "B. subtilis", "<i>B.&nbsp;subtilis</i>", formatted_text, fixed = TRUE
    )
    gsub("\n", "<br>", formatted_text, fixed = TRUE)
  }

  plot_correlations <- correlations |>
    dplyr::mutate(
      country_label = factor(
        country,
        levels = names(country_labels),
        labels = unname(country_labels)
      ),
      pathway_label = format_pathway_label(description),
      neg_log_p_adj = dplyr::if_else(is.na(p_adj), 0, pmin(-log10(p_adj), 5)),
      significance_label = significance_stars(p_adj)
    )
  pathway_order <- plot_correlations |>
    dplyr::group_by(pathway_label) |>
    dplyr::summarise(min_p_adj = min(p_adj, na.rm = TRUE), .groups = "drop") |>
    dplyr::arrange(min_p_adj) |>
    dplyr::pull(pathway_label)
  plot_correlations$pathway_label <- factor(
    plot_correlations$pathway_label,
    levels = rev(pathway_order)
  )
  dot_figure <- ggplot2::ggplot(
    plot_correlations,
    ggplot2::aes(x = country_label, y = pathway_label)
  ) +
    ggplot2::geom_point(
      ggplot2::aes(fill = rho, size = neg_log_p_adj),
      shape = 21,
      color = "black",
      stroke = 0.3
    ) +
    ggplot2::geom_text(
      ggplot2::aes(label = significance_label),
      nudge_x = 0.15,
      nudge_y = 0.15,
      size = 3
    ) +
    ggplot2::scale_fill_gradient2(
      low = "#2166AC",
      mid = "white",
      high = "#B2182B",
      midpoint = 0,
      limits = c(-0.4, 0.4),
      oob = scales::squish,
      na.value = "grey70",
      name = expression("Spearman " * rho)
    ) +
    ggplot2::scale_size_continuous(
      range = c(0.5, 5),
      name = expression(-log[10] * "(p-adj)")
    ) +
    ggplot2::labs(x = "Country", y = "Pathway") +
    ggplot2::theme_classic(base_size = 13, base_family = "Helvetica") +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.text.y = ggtext::element_markdown(size = 8, lineheight = 1.1),
      panel.border = ggplot2::element_rect(color = "black", fill = NA),
      panel.grid.major = ggplot2::element_line(color = "grey90", linewidth = 0.3)
    )

  combined_figure <- cowplot::plot_grid(
    pcoa_figure,
    dot_figure,
    ncol = 1,
    rel_heights = c(1, 1.3),
    labels = c("A", "B"),
    label_size = 16,
    label_fontface = "bold"
  )
  save_output_plot(combined_figure, paths, "figures/Figure_6.png", width = 12, height = 14)

  invisible(list(
    global_permanova = global_result,
    interaction_permanova = interaction_result,
    country_permanova = country_results,
    bmi_permanova = bmi_results,
    deseq2 = functional_contrasts,
    pathway_correlations = correlations
  ))
}

run_functional(paths)
cat("Aim 3 functional analyses complete\n")
