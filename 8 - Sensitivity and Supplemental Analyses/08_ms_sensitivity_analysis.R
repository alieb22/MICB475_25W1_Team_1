# Sensitivity analysis restricted to samples from the MS source dataset.

source(file.path("0 - Metadata Processing", "00_setup.R"))

paths <- list(
  data_root = constant_paths$phyloseq,
  output_root = output_paths$supplemental,
  table_root = file.path(output_paths$supplemental, "tables"),
  figure_root = file.path(output_paths$supplemental, "figures"),
  log_root = file.path(output_paths$supplemental, "logs")
)
ensure_output_dirs(paths)

run_ms_sensitivity <- function(paths) {
  require_packages(c("dplyr", "phyloseq", "tibble", "tidyr", "vegan"))

  ps_rarefied <- readRDS(file.path(paths$data_root, "ps_rarefied.rds"))
  ps_ms <- phyloseq::subset_samples(ps_rarefied, dataset_origin == "ms")
  ps_ms <- phyloseq::prune_taxa(phyloseq::taxa_sums(ps_ms) > 0, ps_ms)

  ms_metadata <- data.frame(phyloseq::sample_data(ps_ms))
  ms_metadata$country <- droplevels(factor(ms_metadata$country))
  ms_metadata$bmi_category <- stats::relevel(
    droplevels(factor(ms_metadata$bmi_category)),
    ref = "normal_weight"
  )

  ms_counts <- ms_metadata |>
    tibble::rownames_to_column("sample_id") |>
    dplyr::count(country, bmi_category, name = "n") |>
    tidyr::complete(country, bmi_category, fill = list(n = 0L)) |>
    dplyr::arrange(country, bmi_category)
  write_output_table(ms_counts, paths, "tables/ms_only_sample_counts.csv")

  ms_distance <- phyloseq::distance(ps_ms, method = "unifrac")
  ms_metadata <- ms_metadata[attr(ms_distance, "Labels"), , drop = FALSE]

  set.seed(475)
  country_only <- vegan::adonis2(
    ms_distance ~ country,
    data = ms_metadata,
    permutations = 999,
    by = "margin"
  )

  set.seed(475)
  country_bmi_interaction <- vegan::adonis2(
    ms_distance ~ country + bmi_category + country:bmi_category,
    data = ms_metadata,
    permutations = 999,
    by = "terms"
  )

  tidy_adonis <- function(result, model_label, retained_terms) {
    result |>
      as.data.frame() |>
      tibble::rownames_to_column("term") |>
      dplyr::filter(term %in% retained_terms) |>
      dplyr::transmute(
        model = model_label,
        term,
        n = nrow(ms_metadata),
        Df,
        SumOfSqs,
        R2,
        F_stat = F,
        p_raw = `Pr(>F)`
      )
  }

  results <- dplyr::bind_rows(
    tidy_adonis(country_only, "country only", "country"),
    tidy_adonis(
      country_bmi_interaction,
      "country + bmi category + interaction",
      c("country", "bmi_category", "country:bmi_category")
    )
  ) |>
    dplyr::group_by(model) |>
    dplyr::mutate(
      p_adj = bh_adjust(p_raw),
      significant = !is.na(p_adj) & p_adj < 0.05
    ) |>
    dplyr::ungroup()
  write_output_table(results, paths, "tables/ms_only_sensitivity.csv")

  invisible(list(counts = ms_counts, results = results))
}

run_ms_sensitivity(paths)
cat("MS-source sensitivity analysis complete\n")
