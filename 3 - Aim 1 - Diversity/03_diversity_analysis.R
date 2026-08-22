# Aim 1: sample accounting, alpha diversity, and beta diversity.

source(file.path("0 - Metadata Processing", "00_setup.R"))

paths <- list(
  data_root = constant_paths$phyloseq,
  output_root = output_paths$aim1,
  table_root = file.path(output_paths$aim1, "tables"),
  figure_root = file.path(output_paths$aim1, "figures"),
  log_root = file.path(output_paths$aim1, "logs")
)
ensure_output_dirs(paths)

run_sample_accounting <- function(paths) {
  metadata <- readr::read_tsv(
    file.path(constant_paths$metadata, "merged_wrangled_metadata.tsv"),
    show_col_types = FALSE
  )
  ps_raw <- readRDS(file.path(constant_paths$phyloseq, "ps_raw.rds"))
  ps_rarefied <- readRDS(file.path(constant_paths$phyloseq, "ps_rarefied.rds"))

  sample_accounting <- tibble::tibble(
    stage = c(
      "harmonized metadata",
      "retained after QIIME2 processing",
      "retained after rarefaction to 11,500"
    ),
    n = c(
      nrow(metadata),
      phyloseq::nsamples(ps_raw),
      phyloseq::nsamples(ps_rarefied)
    )
  )

  metadata_by_country <- metadata |>
    dplyr::count(country, name = "n") |>
    dplyr::mutate(stage = "harmonized metadata")
  raw_by_country <- data.frame(phyloseq::sample_data(ps_raw)) |>
    dplyr::count(country, name = "n") |>
    dplyr::mutate(stage = "retained after QIIME2 processing")
  rarefied_by_country <- data.frame(phyloseq::sample_data(ps_rarefied)) |>
    dplyr::count(country, name = "n") |>
    dplyr::mutate(stage = "retained after rarefaction to 11,500")

  sample_by_country <- dplyr::bind_rows(
    metadata_by_country,
    raw_by_country,
    rarefied_by_country
  ) |>
    dplyr::select(stage, country, n) |>
    dplyr::arrange(stage, country)

  write_output_table(sample_accounting, paths, "tables/sample_accounting.csv")
  write_output_table(
    sample_by_country,
    paths,
    "tables/sample_accounting_by_country.csv"
  )
}

run_alpha_beta <- function(paths) {
  require_packages(c(
    "dplyr", "ggplot2", "patchwork", "picante", "phyloseq", "tibble",
    "vegan", "viridis"
  ))

  ps_rarefied <- readRDS(file.path(paths$data_root, "ps_rarefied.rds"))
  country_labels <- c(
    argentina = "Argentina", canada = "Canada", colombia = "Colombia",
    scotland = "Scotland", spain = "Spain", usa = "United States"
  )
  bmi_labels <- c(
    normal_weight = "Normal Weight", overweight = "Overweight", obese = "Obese"
  )

  shannon <- phyloseq::estimate_richness(ps_rarefied, measures = "Shannon") |>
    tibble::rownames_to_column("sample_id")
  faith <- picante::pd(
    t(phyloseq::otu_table(ps_rarefied)),
    phyloseq::phy_tree(ps_rarefied),
    include.root = FALSE
  ) |>
    as.data.frame() |>
    tibble::rownames_to_column("sample_id") |>
    dplyr::select(sample_id, PD)
  rare_metadata <- data.frame(phyloseq::sample_data(ps_rarefied)) |>
    tibble::rownames_to_column("sample_id")
  alpha_data <- rare_metadata |>
    dplyr::left_join(shannon, by = "sample_id") |>
    dplyr::left_join(faith, by = "sample_id")

  correlation_family <- function(metric_column, metric_label) {
    alpha_data |>
      dplyr::group_by(country) |>
      dplyr::summarise(
        n = dplyr::n(),
        test = list(suppressWarnings(stats::cor.test(
          bmi,
          .data[[metric_column]],
          method = "spearman",
          exact = FALSE
        ))),
        .groups = "drop"
      ) |>
      dplyr::transmute(
        metric = metric_label,
        country,
        n,
        rho = vapply(test, function(result) unname(result$estimate), numeric(1)),
        p_raw = vapply(test, function(result) result$p.value, numeric(1))
      )
  }

  alpha_results <- dplyr::bind_rows(
    correlation_family("Shannon", "Shannon"),
    correlation_family("PD", "Faith's PD")
  ) |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    ) |>
    dplyr::arrange(metric, country)
  write_output_table(alpha_results, paths, "tables/alpha_diversity_spearman.csv")

  alpha_long <- dplyr::bind_rows(
    alpha_data |>
      dplyr::transmute(
        sample_id,
        country,
        bmi_category,
        metric = "Shannon",
        value = Shannon
      ),
    alpha_data |>
      dplyr::transmute(
        sample_id,
        country,
        bmi_category,
        metric = "Faith's PD",
        value = PD
      )
  ) |>
    dplyr::filter(!is.na(country), !is.na(bmi_category), !is.na(value)) |>
    dplyr::mutate(
      country = factor(country, levels = names(country_labels)),
      bmi_category = factor(bmi_category, levels = names(bmi_labels))
    )

  calculate_kruskal <- function(family_data) {
    test <- stats::kruskal.test(value ~ bmi_category, data = family_data)
    tibble::tibble(
      n = nrow(family_data),
      H_stat = as.numeric(test$statistic),
      df = as.numeric(test$parameter),
      p_raw = test$p.value
    )
  }

  kruskal_results <- alpha_long |>
    dplyr::group_by(metric, country) |>
    dplyr::group_modify(~calculate_kruskal(.x)) |>
    dplyr::ungroup() |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    ) |>
    dplyr::arrange(metric, country)
  write_output_table(kruskal_results, paths, "tables/alpha_diversity_kruskal.csv")

  significant_families <- kruskal_results |>
    dplyr::filter(significant) |>
    dplyr::select(metric, country)

  calculate_pairwise <- function(family_data) {
    present_groups <- levels(droplevels(family_data$bmi_category))
    comparisons <- utils::combn(present_groups, 2L, simplify = FALSE)
    pairwise_rows <- lapply(comparisons, function(groups) {
      comparison_data <- family_data |>
        dplyr::filter(bmi_category %in% groups) |>
        dplyr::mutate(bmi_category = droplevels(bmi_category))
      test <- suppressWarnings(stats::wilcox.test(
        value ~ bmi_category,
        data = comparison_data,
        exact = FALSE
      ))
      tibble::tibble(
        group1 = groups[[1]],
        group2 = groups[[2]],
        n1 = sum(comparison_data$bmi_category == groups[[1]]),
        n2 = sum(comparison_data$bmi_category == groups[[2]]),
        W_stat = as.numeric(test$statistic),
        p_raw = test$p.value
      )
    }) |>
      dplyr::bind_rows() |>
      dplyr::mutate(
        p_adj = stats::p.adjust(p_raw, method = "holm"),
        significant = !is.na(p_adj) & p_adj < 0.05
      )
    pairwise_rows
  }

  pairwise_results <- alpha_long |>
    dplyr::inner_join(significant_families, by = c("metric", "country")) |>
    dplyr::group_by(metric, country) |>
    dplyr::group_modify(~calculate_pairwise(.x)) |>
    dplyr::ungroup() |>
    dplyr::arrange(metric, country, p_adj)
  write_output_table(
    pairwise_results,
    paths,
    "tables/alpha_diversity_pairwise_wilcoxon.csv"
  )

  pairwise_annotations <- pairwise_results |>
    dplyr::filter(significant) |>
    dplyr::group_by(metric, country) |>
    dplyr::arrange(p_adj, .by_group = TRUE) |>
    dplyr::mutate(annotation_order = dplyr::row_number()) |>
    dplyr::ungroup() |>
    dplyr::left_join(
      alpha_long |>
        dplyr::group_by(metric, country) |>
        dplyr::summarise(
          panel_max = max(value),
          panel_range = diff(range(value)),
          .groups = "drop"
        ),
      by = c("metric", "country")
    ) |>
    dplyr::mutate(
      panel_range = dplyr::if_else(panel_range > 0, panel_range, 1),
      country_index = match(as.character(country), names(country_labels)),
      group1_index = match(group1, names(bmi_labels)),
      group2_index = match(group2, names(bmi_labels)),
      x = country_index + c(-0.25, 0, 0.25)[group1_index],
      xend = country_index + c(-0.25, 0, 0.25)[group2_index],
      y = panel_max + panel_range * (0.08 + 0.10 * (annotation_order - 1)),
      tick_height = panel_range * 0.025,
      label = significance_stars(p_adj)
    )

  make_supplemental_alpha_panel <- function(metric_label, y_label) {
    panel_annotations <- pairwise_annotations |>
      dplyr::filter(metric == metric_label)
    ggplot2::ggplot(
      alpha_long |>
        dplyr::filter(metric == metric_label),
      ggplot2::aes(x = country, y = value, fill = bmi_category)
    ) +
      ggplot2::geom_boxplot(
        position = ggplot2::position_dodge(width = 0.75),
        width = 0.7,
        outlier.shape = NA,
        linewidth = 0.6
      ) +
      ggplot2::geom_segment(
        data = panel_annotations,
        ggplot2::aes(x = x, xend = xend, y = y, yend = y),
        inherit.aes = FALSE,
        linewidth = 0.6
      ) +
      ggplot2::geom_segment(
        data = panel_annotations,
        ggplot2::aes(x = x, xend = x, y = y, yend = y - tick_height),
        inherit.aes = FALSE,
        linewidth = 0.6
      ) +
      ggplot2::geom_segment(
        data = panel_annotations,
        ggplot2::aes(x = xend, xend = xend, y = y, yend = y - tick_height),
        inherit.aes = FALSE,
        linewidth = 0.6
      ) +
      ggplot2::geom_text(
        data = panel_annotations,
        ggplot2::aes(x = (x + xend) / 2, y = y + tick_height, label = label),
        inherit.aes = FALSE,
        size = 4
      ) +
      viridis::scale_fill_viridis(discrete = TRUE, option = "D", labels = bmi_labels) +
      ggplot2::scale_x_discrete(labels = country_labels) +
      ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0.04, 0.28))) +
      ggplot2::labs(x = "Country", y = y_label, fill = NULL) +
      ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
      ggplot2::theme(
        axis.title = ggplot2::element_text(face = "bold"),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        legend.position = "right"
      )
  }

  supplemental_alpha_figure <- (
    make_supplemental_alpha_panel("Shannon", "Shannon Diversity Index") /
      make_supplemental_alpha_panel(
        "Faith's PD",
        "Faith's Phylogenetic Diversity"
      )
  ) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(legend.position = "right")
  save_output_plot(
    supplemental_alpha_figure,
    paths,
    "figures/Supplemental_Figure_1.png",
    width = 12,
    height = 14
  )

  make_alpha_panel <- function(metric_column, metric_label, y_label) {
    annotations <- alpha_results |>
      dplyr::filter(metric == metric_label) |>
      dplyr::mutate(
        label = paste0(
          "ρ = ", format_stat(rho, 3),
          ", p-adj = ", format_stat(p_adj, 3)
        )
      )

    ggplot2::ggplot(
      alpha_data,
      ggplot2::aes(x = bmi, y = .data[[metric_column]], colour = bmi_category)
    ) +
      ggplot2::geom_point(size = 2.3, alpha = 0.7) +
      ggplot2::geom_smooth(
        method = "lm", se = TRUE, color = "black", fill = "grey80", linewidth = 0.8
      ) +
      ggplot2::geom_text(
        data = annotations,
        ggplot2::aes(x = Inf, y = Inf, label = label),
        inherit.aes = FALSE,
        hjust = 1.05,
        vjust = 1.5,
        size = 3.2
      ) +
      viridis::scale_color_viridis(discrete = TRUE, option = "D", labels = bmi_labels) +
      ggplot2::facet_wrap(~country, labeller = ggplot2::labeller(country = country_labels)) +
      ggplot2::labs(x = "Body Mass Index", y = y_label, color = NULL) +
      ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
      ggplot2::theme(
        axis.title = ggplot2::element_text(face = "bold"),
        legend.position = "right",
        strip.background = ggplot2::element_rect(fill = "grey20", color = NA),
        strip.text = ggplot2::element_text(color = "white", face = "bold")
      )
  }

  alpha_figure <- (
    make_alpha_panel("Shannon", "Shannon", "Shannon Diversity Index") /
      make_alpha_panel("PD", "Faith's PD", "Faith's Phylogenetic Diversity")
  ) +
    patchwork::plot_layout(guides = "collect") +
    patchwork::plot_annotation(tag_levels = "A") &
    ggplot2::theme(legend.position = "right")
  save_output_plot(alpha_figure, paths, "figures/Figure_1.png", width = 12, height = 12)

  unifrac <- phyloseq::distance(ps_rarefied, method = "unifrac")
  unifrac_matrix <- as.matrix(unifrac)
  beta_metadata <- data.frame(phyloseq::sample_data(ps_rarefied))
  beta_metadata <- beta_metadata[rownames(unifrac_matrix), , drop = FALSE]

  set.seed(475)
  beta_results <- lapply(sort(unique(as.character(beta_metadata$country))), function(cntry) {
    country_data <- beta_metadata[beta_metadata$country == cntry, , drop = FALSE]
    country_distance <- stats::as.dist(
      unifrac_matrix[rownames(country_data), rownames(country_data)]
    )
    result <- vegan::adonis2(
      country_distance ~ bmi_category,
      data = country_data,
      permutations = 999,
      by = "margin"
    )
    tibble::tibble(
      country = cntry,
      n = nrow(country_data),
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
  write_output_table(beta_results, paths, "tables/beta_diversity_permanova.csv")

  beta_annotations <- beta_results |>
    dplyr::mutate(
      label = paste0(
        "R² = ", format_stat(R2, 3),
        ", p-adj = ", format_stat(p_adj, 3)
      )
    )
  beta_ordination <- phyloseq::ordinate(ps_rarefied, method = "PCoA", distance = unifrac)
  beta_figure <- phyloseq::plot_ordination(ps_rarefied, beta_ordination, color = "bmi_category") +
    ggplot2::geom_point(size = 3.0, alpha = 0.7) +
    ggplot2::stat_ellipse(
      ggplot2::aes(group = bmi_category, color = bmi_category),
      linewidth = 0.8,
      type = "norm",
      alpha = 0.7
    ) +
    ggplot2::geom_text(
      data = beta_annotations,
      ggplot2::aes(x = Inf, y = Inf, label = label),
      inherit.aes = FALSE,
      hjust = 1.05,
      vjust = 1.5,
      size = 3.2
    ) +
    viridis::scale_color_viridis(discrete = TRUE, option = "D", labels = bmi_labels) +
    ggplot2::facet_wrap(~country, labeller = ggplot2::labeller(country = country_labels)) +
    ggplot2::labs(color = NULL) +
    ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
    ggplot2::theme(
      legend.position = "right",
      strip.background = ggplot2::element_rect(fill = "grey20", color = NA),
      strip.text = ggplot2::element_text(color = "white", face = "bold")
    )
  save_output_plot(beta_figure, paths, "figures/Figure_2.png", width = 12, height = 6)

  invisible(list(
    alpha = alpha_results,
    alpha_kruskal = kruskal_results,
    alpha_pairwise = pairwise_results,
    beta = beta_results
  ))
}

run_sample_accounting(paths)
run_alpha_beta(paths)
cat("Aim 1 diversity analyses complete\n")
