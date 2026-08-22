# Aim 2: phylum composition and core genera.

source(file.path("0 - Metadata Processing", "00_setup.R"))

paths <- list(
  data_root = constant_paths$phyloseq,
  output_root = output_paths$aim2,
  table_root = file.path(output_paths$aim2, "tables"),
  figure_root = file.path(output_paths$aim2, "figures"),
  log_root = file.path(output_paths$aim2, "logs")
)
ensure_output_dirs(paths)

run_phylum_core <- function(paths) {
  require_packages(c(
    "cowplot", "dplyr", "ggplot2", "microbiome", "phyloseq", "tibble",
    "UpSetR", "viridis"
  ))

  country_labels <- c(
    argentina = "Argentina", canada = "Canada", colombia = "Colombia",
    scotland = "Scotland", spain = "Spain", usa = "United States"
  )
  bmi_labels <- c(
    normal_weight = "Normal Weight", overweight = "Overweight", obese = "Obese"
  )
  bmi_levels <- names(bmi_labels)

  ps_rarefied <- readRDS(file.path(paths$data_root, "ps_rarefied.rds"))
  phylum_relative <- phyloseq::tax_glom(ps_rarefied, taxrank = "Phylum") |>
    phyloseq::transform_sample_counts(function(counts) counts / sum(counts)) |>
    phyloseq::psmelt() |>
    dplyr::group_by(country, bmi_category, Phylum) |>
    dplyr::summarise(mean_relative_abundance = mean(Abundance), .groups = "drop") |>
    dplyr::mutate(
      Phylum = gsub("^p_", "", Phylum),
      Phylum = gsub("_", " ", Phylum),
      bmi_category = factor(bmi_category, levels = bmi_levels)
    ) |>
    dplyr::arrange(bmi_category, country, Phylum)
  write_output_table(phylum_relative, paths, "tables/phylum_relative_abundance.csv")

  phylum_figure <- ggplot2::ggplot(
    phylum_relative,
    ggplot2::aes(x = country, y = mean_relative_abundance, fill = Phylum)
  ) +
    ggplot2::geom_bar(stat = "identity", color = "black", width = 0.7) +
    ggplot2::scale_fill_viridis_d(option = "turbo", name = "Phylum") +
    ggplot2::scale_x_discrete(labels = country_labels) +
    ggplot2::facet_wrap(
      ~bmi_category,
      labeller = ggplot2::labeller(bmi_category = bmi_labels)
    ) +
    ggplot2::labs(x = "Country", y = "Relative Abundance") +
    ggplot2::theme_classic(base_size = 14, base_family = "Helvetica") +
    ggplot2::theme(
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      axis.title = ggplot2::element_text(face = "bold"),
      legend.title = ggplot2::element_text(face = "bold"),
      strip.background = ggplot2::element_rect(fill = "grey20", color = NA),
      strip.text = ggplot2::element_text(color = "white", face = "bold")
    )
  save_output_plot(phylum_figure, paths, "figures/Figure_3.png", width = 10, height = 6)

  ps_glom <- readRDS(file.path(paths$data_root, "ps_glom.rds"))
  ps_glom_relative <- phyloseq::transform_sample_counts(ps_glom, function(counts) counts / sum(counts))
  metadata <- data.frame(phyloseq::sample_data(ps_glom_relative))
  taxonomy <- as.data.frame(phyloseq::tax_table(ps_glom_relative)) |>
    tibble::rownames_to_column("taxon_id") |>
    dplyr::transmute(
      taxon_id,
      Genus = gsub("_", " ", gsub("^g__", "", Genus))
    )
  countries <- sort(unique(as.character(metadata$country)))

  core_rows <- list()
  core_index <- 1L
  for (bmi_group in bmi_levels) {
    for (country_name in countries) {
      keep_samples <- rownames(metadata)[
        as.character(metadata$bmi_category) == bmi_group &
          as.character(metadata$country) == country_name
      ]
      subset <- phyloseq::prune_samples(keep_samples, ps_glom_relative)
      subset <- phyloseq::prune_taxa(phyloseq::taxa_sums(subset) > 0, subset)
      members <- microbiome::core_members(subset, detection = 0, prevalence = 0.8)
      core_rows[[core_index]] <- tibble::tibble(
        country = country_name,
        bmi_category = bmi_group,
        taxon_id = members
      ) |>
        dplyr::left_join(taxonomy, by = "taxon_id") |>
        dplyr::filter(!is.na(Genus), nzchar(Genus))
      core_index <- core_index + 1L
    }
  }
  core_table <- dplyr::bind_rows(core_rows) |>
    dplyr::distinct(country, bmi_category, Genus, .keep_all = TRUE) |>
    dplyr::arrange(bmi_category, country, Genus)
  write_output_table(core_table, paths, "tables/core_genera.csv")

  upset_paths <- stats::setNames(
    file.path(paths$figure_root, paste0("core_", bmi_levels, ".png")),
    bmi_levels
  )
  for (bmi_group in bmi_levels) {
    sets <- lapply(countries, function(country_name) {
      core_table$Genus[
        core_table$bmi_category == bmi_group & core_table$country == country_name
      ]
    })
    names(sets) <- unname(country_labels[countries])
    destination <- safe_output_path(paths, "figures", paste0("core_", bmi_group, ".png"))
    grDevices::png(destination, width = 10, height = 6, units = "in", res = 600)
    tryCatch(
      print(UpSetR::upset(
        UpSetR::fromList(sets),
        nsets = length(sets),
        nintersects = NA,
        order.by = "degree",
        decreasing = TRUE,
        mainbar.y.label = "Number of genera",
        sets.x.label = "Core genera per country",
        mainbar.y.max = 16,
        text.scale = c(1.5, 1.3, 1.3, 1.0, 1.5, 1.3)
      )),
      finally = grDevices::dev.off()
    )
  }

  image_panel <- function(path) cowplot::ggdraw() + cowplot::draw_image(path)
  figure_4 <- cowplot::plot_grid(
    image_panel(upset_paths[["normal_weight"]]),
    image_panel(upset_paths[["overweight"]]),
    image_panel(upset_paths[["obese"]]),
    ncol = 1,
    labels = c("A", "B", "C"),
    label_size = 16,
    label_fontface = "bold"
  )
  save_output_plot(figure_4, paths, "figures/Figure_4.png", width = 10, height = 18)

  invisible(list(phylum = phylum_relative, core = core_table))
}

run_phylum_core(paths)
cat("Aim 2 composition analyses complete\n")
